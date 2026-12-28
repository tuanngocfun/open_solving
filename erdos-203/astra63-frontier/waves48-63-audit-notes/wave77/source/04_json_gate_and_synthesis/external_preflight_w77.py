#!/usr/bin/env python3
"""Standalone external preflight verifier for Wave 77 Super-Swarm.

Validates:
- Clean repo HEAD == ef8dc04d0bee3723553c899443fb08095dca5121
- 140/140 transitive SHA-256 pins (64 prior + 76 wave76/review/*), CRLF=0, bareCR=0
- ZIP CRC, POSIX safe paths, no duplicates/symlinks/dirs/bytecode
- Bijective SHA256SUMS.txt over all manifest files
- Extracted directory byte equality with ZIP contents (incl. no empty dirs/symlinks)
- 17/17 negative archive tamper tests (when --run-neg-tests is set)
- Dispatches run_w77_unified_gate.py (when --dispatch-gate is set)
"""
import argparse
import hashlib
import os
import pathlib
import stat
import subprocess
import sys
import tempfile
import zipfile

EXPECTED_HEAD = "ef8dc04d0bee3723553c899443fb08095dca5121"
SUBDIR = "erdos-203/astra63-frontier/waves48-63-audit-notes"

TRANSITIVE_PINS = {
    "wave65/review/derived-h3/certify_beta11_h3_all_minors.py": "69e502a9421bd3ee49f93fc7ab90af40e154787abad5921e55d15cc5145569cd",
    "wave65/review/derived-h3/h3_full_pinned.tsv": "62cac62ccee61cf23342d1f0a6ad64cf7ffa816eddcb8f292d2dee8e19285b50",
    "wave65/review/derived-primality/max_primes.json": "28d5a54e1b21d05242cdca5a40e5ff754d52c7ca8ff15447ea90caec591ac0fd",
    "wave65/review/derived-primality/verify_max_primes.py": "4ffe600fc7151e1caad409a936777bdf4d98cbe41443ef92f57f56c9cab1f49d",
    "wave66/source/01_issue4_live_and_primality/p173_ecpp_cert.json": "d91701512bcea764d73354a96bf83516817b93f6be6a50cfa0650c1736b7b65e",
    "wave66/source/02_issue3_replay_and_s18/s18_regen_in95_10.tsv": "55934b36fd007fb7e6e756fd7b4af648f0129e5d1e443a053db36f0535bd1ad0",
    "wave66/source/03_dir1_2m_2p5m_14col/chunk_2m_w66_250_in.tsv": "52d6329063129985f45be42b182a0f49281ec727be385189f0fda51e5aac0e2c",
    "wave66/source/03_dir1_2m_2p5m_14col/gl_2M_2p5M_w66_250_14col.tsv": "bea5052c7f2ec7c2b96bf7059c4958fb5225e9dce37576387fc7c46e0fb057d5",
    "wave66/source/03_dir1_2m_2p5m_14col/gl_2M_2p5M_w66_250_raw.tsv": "2bf30c797151dde559f3b5e443c15c01ed1d5fe3e249b9f18ed0ba33b9830111",
    "wave67/provenance-w64/selected/wave_63/w63_s5_S18/s18_in95_100_sb_w63.tsv": "3413714d49bfa8d55967c305f835a6d6f9437b00c7b9c796b1f06acf2b1da610",
    "wave67/review/derived-ecpp/historical_cache_w66.json": "b336a3e54c91337dcce98030817fc76f7dd3decb2ac91f72fae2bf1c98d938bd",
    "wave67/review/derived-finite/d1_strict_corrected_w66_250.tsv": "af115f8341cbb0c9097883f286fecd8fe0db6913ade2c67e1659186a2f96f22e",
    "wave67/review/derived-h3/check_large_q_remainders.py": "1c8b65f90a4d9e4d245b70511b5634ba49aa803dd0ee01db0a8b6217536be9c7",
    "wave67/review/derived-h3/verify_small_geometry.cpp": "7d7ba5c4dd7946c2deeaf1e0046f352e25c4bc5e18868ac35c2771564c4965ac",
    "wave67/source/02_ecpp_strict_and_cache/verify_ecpp_strict_w67.py": "b891a90ca71aff3119f829b7862d40b41b2f82cd743f5bb1b9e214e1d7a40318",
    "wave68/source/05_track_b_w64_provenance_and_s18_regen/s18_regen_in95_10_20_w68.tsv": "363af894ef14fdd795e4ccddd9fdf53d3ce8323a905a78b8089945f8e7d66b2c",
    "wave69/source/04_track_b_s17_191_audit_and_s18_batch40/s18_regen_in95_20_60_w69.tsv": "424cacf5f03f196bf58ff13768c3461eb2d0c4eeb003f8e963c6e479aeb279e5",
    "wave70/review/d1/independent_d1_full.py": "9860ea7ba32faa58efcac37cf2fbbb62f6e811f4a15688f30553284fbc5ec6a0",
    "wave70/source/02_track_a_consolidated_strict_primality_and_geometry/run_w70_strict_primality_and_geometry.py": "ad399279a1ee7d72680b5d450d8629bb1142c97d6cfb026bdd28002c615a26ac",
    "wave71/source/04_s18_fresh_replay_and_union/s18_fresh_in95_60_187_w71.tsv": "6a45fab3614fda22a42d476ceaddf047c9cd46ce638f4b709b8cbaf9833c0b62",
    "wave72/review/tail/low_order_certificate.json": "175f0087d175b63138d2f715924dc36c6583a7f51f0a91804493e09bcd7106eb",
    "wave72/review/tail/verify_low_order.py": "60f05e7bdf9d3ed19b7870453bb8180c228456557b3f2eff2d3baeea1f26884e",
    "wave73/review/h3/replay_factor_inputs.py": "03c87d0d3297bd49f7dce8b888ba3094613985f5598c2fecde4635f912fc9576",
    "wave73/review/h3/test_scope_regressions.py": "09130c535e6d026bcc664019f3fac87f7a7fee4811c6cc8771b71304573d97e6",
    "wave73/review/h3/verify_all48_scope.py": "199b38ea529fa348bbe69430e2590f4d5453cdf1ade83a2829f54673f4832c74",
    "wave73/review/peeling/mixed_floor_corrections.json": "1f5a9a888b2377e404f70ba11639c559cc5c484d6ad404e812e441453f313032",
    "wave73/source/01_h3_full_48_support_ledger/h3_support_all48.jsonl": "92bf70ce21ebb023e5b9b467d39a933efc3917f71b61f6cc0221f9facb4138b2",
    "wave73/source/04_locked_upstream_tracks/run_w73_upstream_scoped_checks.py": "433c9d04f4cc309f587b597988c15682dde1ec3a364d94c3ceba76d00c665b54",
    "wave74/review/algebra/check_d2_extra_case.py": "d7ef02255a0e59d04aedcbf069db6165b23c7ad04ebce62f77623bcf6fc3d29a",
    "wave74/review/algebra/check_h3_det_content.py": "c37b90f723046310e677405968727faa8feccba365be8e03379dbea20d373061",
    "wave74/review/algebra/check_reciprocal_branch.py": "4f59d00d7dc3ee96e23bb9178a3256a7f5ceab05256ac7d1e7ace5251c53a89a",
    "wave74/review/census/run_any_d2.py": "1ec59d8e439af3ed0c4b107e148b939bfd16af7a97ffc7d8095b389e6c101925",
    "wave74/review/census/verify_output.py": "6d9c9afc5355daec5b19b96d4b0055f026d452c7869124a0335c84a948ad4162",
    "wave74/review/census/verify_toy.py": "4ff2f3720f48b3535660fe9ac460d4c0d6c000bea5197bde2037465a608d3ec6",
    "wave74/review/cutoff/independent_cutoff.py": "9255797fca8eb513da837d89773be70e63e673fd4984c6bd9f1fa0a196ed6a99",
    "wave74/review/gate/GATE_AUDIT.md": "e991f311780be797faa89c0d28a35e43340f02425bd55aea4ec4112ca4f74a12",
    "wave74/review/geometry/verify_geometry_independent.py": "235160256a9c0b0af6ee9fb4011852617954011485cbf04f9c5ca0ff2127e3ad",
    "wave74/review/local/check_partition.py": "8fa5d38a03b31a3e625a54ac8e5f5539b01eefddd69960eb07518bff1e284255",
    "wave74/review/root/verify_pinned_archive.py": "531ea1def8d0201ec0e54e8fda9b448ac211a32ab20f58502a99644b9d4cf420",
    "wave74/source/02_incidence_peeling_and_escape/w74_mixed_pools.cpp": "a1e7fce86a60b393cbe4a3a28007e9f892531b208b8261e210a45057ee4195c1",
    "wave74/source/05_byte_bound_gate_and_synthesis/check_archive_completeness_w74.py": "214cdaee19787933dcd0ecd5ed98f32754a244c99d4fe03e431e1c5a27056a8f",
    "wave74/source/05_byte_bound_gate_and_synthesis/run_w74_unified_gate.py": "2033eb2a932458d3d35db2b5ea70781316ab741dbed59c155b51034fa0c1ad27",
    "wave75/review/VERDICT.md": "ef545aefc5b697471f2a5718290e9541654ddd9b361b6eb3b509a622bfb9d558",
    "wave75/review/algebra/check_boundary.py": "8215e6847919a621bb72deb9767555bb482a7d0874215e42c0b6a38eb1131dfe",
    "wave75/review/algebra/check_v2zero_support.py": "35a426dcebe0447400f84e3e267ca7ffe4e380f0804bfe9d2b294561c6eb1e49",
    "wave75/review/census/test_parser_mock.py": "8a9724c72008b26cc1af34de80d54af64f76e89c4912e30ac5a35f6713ebb773",
    "wave75/review/council/check_geometry_prime_powers.py": "75ae9962e218d2d003c05f3606bbbe85c4768a0c97a98fa6c2cfd1c595d903ad",
    "wave75/review/council/check_tail.py": "775025fcc6663a35cd149b1afb4cea588c06b80e3ee27ce4e0c73c29374a5490",
    "wave75/review/hensel/check_lifts_all.py": "946f55e626b06a3af3bd38eae8e0c06bda3a45f2497542c40907e380a24d653c",
    "wave75/review/rank/verify_m2_candidates.py": "ffca523c2f8cf8951185e210704f175553f9d9169d59077bd30ac8ca22c4d6ee",
    "wave75/review/root/GATE_AUDIT.md": "d9c9324f8382cbd9039e73f6a6f9f65b474a19c0a4ce1657d666e2ff824b645c",
    "wave75/review/root/verify_input.py": "56f73cac4768aba672bdf205855fe730e7d88b0f5a3ed1012166a5e2dbc38bd2",
    "wave75/source/01_h3_all61_v2zero_and_algebra/w75_t01_v2zero.py": "8ed3225378683c76063142e37d447619cc006834ff7b74c79463b668f62dfeda",
    "wave75/source/01_h3_all61_v2zero_and_algebra/w75_t02_all61_rankdrops.py": "5b13a4592beb2ed6dbae4eb2669250d41832de557713e58e1ce242641c80bc09",
    "wave75/source/01_h3_all61_v2zero_and_algebra/w75_t03_symbolic_and_reciprocal.py": "05df91b7a152984ae8af58918b4e35d2fff7e2a93a6d985384b97aab7ae24af7",
    "wave75/source/01_h3_all61_v2zero_and_algebra/w75_t04_centering_necessity.py": "413afb3cfd21783e8b29fb8272f78f7dd5403cbdb2f774416720cfd019f795c9",
    "wave75/source/01_h3_all61_v2zero_and_algebra/w75_t05_local_equivalence.py": "f1602eebba0b20d908762f701be881e17296f3ab4ead8b16396049630d6467fc",
    "wave75/source/02_corrected_escape_and_strict_66_census/w75_mixed_pools_and_alld2.cpp": "a5f6614cb7e4f0a7b1018d266c5b4ef5026174bf06628fa1eea9ece327f544fc",
    "wave75/source/02_corrected_escape_and_strict_66_census/w75_t06_corrected_escape.py": "c11f48baa9fffc37cbdce4c8d24b6a6a2a084e99fb39769c8de30713d5b532bb",
    "wave75/source/02_corrected_escape_and_strict_66_census/w75_t08_strict_census.py": "c79bb860a22352a2cbd169ccd5f4337b971cc0994e4fab8cbe2c771a7e793ec7",
    "wave75/source/03_dynamic_cutoff_free_192_and_crt/w75_t07_dynamic_cutoff_and_crt.py": "26293e37f7ac8a9c817e31e34bd88a0fe38df141f72293317b8cbf39db481614",
    "wave75/source/04_global_lifting_models_and_bridges/w75_t09_lifting_models_and_bridges.py": "2a95d2f442061d76ab78fb04f43240dba06588c99b7b5622799af991e6000941",
    "wave75/source/05_external_preflight_gate_and_synthesis/external_preflight_w75.py": "bb874b0133cef1e2ab801b3c54bdb3b2597a40fb826904fd4caf0b1a125b12cf",
    "wave75/source/05_external_preflight_gate_and_synthesis/run_w75_unified_gate.py": "67bd7dcc58e00fda601abefe91607a0a0080791441ebd5a3ee6f81601a658131",
    "wave76/review/SHA256SUMS.txt": "c0aed10b5b540cc92d36413693547367aa0a7b598c190256bc1fdf51b68a051e",
    "wave76/review/VERDICT.md": "65b7440281118158111cc90220e23f68c1ce1b2dfbf9c23aa787dde2c2eae7cc",
    "wave76/review/algebra/REVIEW.md": "2ca792ee679a8769669126961c176ff16974a485a8db5d38e7902a7481091af4",
    "wave76/review/algebra/check_centering_independent.log": "e979e3b5b30a8cbdd527f0c11e5350b93c736c82741d347748379075d35d5a36",
    "wave76/review/algebra/check_centering_independent.py": "4df0329ac13eead4900284f67991f62a144ccb627dcaccf988707fb6c6905d1c",
    "wave76/review/algebra/check_v2zero_all_branches.log": "c2bc3a89590b418cb6c8e7768d2936cfd52fe04624d0f1f48373dff544e384ec",
    "wave76/review/algebra/check_v2zero_all_branches.py": "8ca78b2e09d850c55c8ca395224d0d17a465956f300ab0bd1ca10533e719364b",
    "wave76/review/algebra/check_v2zero_ordinary.log": "8c439242c470814790448438c3f912ecd81e0097da85d1589ea0ab51478b422b",
    "wave76/review/algebra/check_v2zero_ordinary.py": "b91c330792d485146b43c18ff9b35fa9153134b4e60ebb55c3388bdb5c14a7eb",
    "wave76/review/algebra/t01.log": "0ff342bd7b026d6aa6ca4e65b5e8fd77ea839f20ca51e936633b0e489a42edb9",
    "wave76/review/algebra/t03.log": "30f0011ea58297e840f54fe2bddccbd0a4d3f7befd8d259166368fe084f61d6f",
    "wave76/review/census/REVIEW.md": "a0adf1b58d36e3c8295922da9d8371549b50969f496b883a26468d337740cea3",
    "wave76/review/census/check_resolver_precedence.py": "7cdba362b14b19b9070742ecd6c314e264e4d608dde40704fe1200a95d2b2853",
    "wave76/review/census/full_66_raw.log": "d4ff0fa634c6e597b6b2dd134c36643e739612b7725f2a2aa52d25a7a59b8c10",
    "wave76/review/census/full_66_time.log": "3f55a35f35fab77bf705a603f7933bc6d249bb13d0ef8b2220485af4edda7938",
    "wave76/review/census/full_66_verified.log": "44d9dded46011f40f9be3cfb9610cd3235f03013931e1076edb04af674e93155",
    "wave76/review/census/independent_toy.log": "6f3a3a690da03e37785119f305ef3fe5eb174c30efe0bcfe0a16875bab640f63",
    "wave76/review/census/prime_count.log": "71cb8cadbbd68677241525df1a121a5c37cee549e781dcd300c48ae5b54cc55e",
    "wave76/review/census/resolver_mock.log": "d4e2cd9d20250aa66787629bb6f57a1903622dda5192173795750883a68cdf7d",
    "wave76/review/census/t09_quick.log": "fdf92477a7c9d0f4f716736e44c451ac62caee8b44223de9a2938e93b074d548",
    "wave76/review/census/verify_full_raw.py": "21613789321b789b2033929da525b3858325eaa6de49c5d703035e8fd3dcd0eb",
    "wave76/review/census/verify_prime_count.py": "a5011f023173d7d7b09e3909d73eb632c4b53b5273b983ec66854a783afcb7a4",
    "wave76/review/council/check_lift_extra_independent.py": "1d197e72701fd0149e32fd5ae6607b003a99e440b914034660c225cb24f442dd",
    "wave76/review/council/geometry.md": "38eab09f7ed47862629d3158a83255d33ebec8c50d966269d2bd8417ce1a01b2",
    "wave76/review/council/geometry_extra_replay.log": "1d4015c86a5d0b8d21d7c9fe5d44ca91e2795280cfd51577346d1d215ad4c1c2",
    "wave76/review/council/geometry_independent.log": "2dcade938f9c5bf5fffc79193bfbd580dbd8ff8ac57e177ef537290ce30c16c0",
    "wave76/review/council/tail.md": "ce4ec4d822250dc8d84768206135102dad7326a2d6fc8c1f879e6881d1857596",
    "wave76/review/council/tail_check.log": "58ab99300ca70e63e329642923e8575f163a1df681d00d9ab3017590d6b2e3ef",
    "wave76/review/council/tail_check.py": "15f0619db9d56475cd8563c3589b0f9550b794a3b96fac7a860c1a901a370d40",
    "wave76/review/geometry/REVIEW.md": "4af08756a4a295a11010773b5fb9660daa6499d80ceb5d44259eb5a550384d40",
    "wave76/review/geometry/check_extra_min.py": "9f644f922d09155fca934a1fe0d0594755424b744dc8505bd193fcf146bd88b8",
    "wave76/review/geometry/check_single_extra.py": "d5b23f71439e4cb5e5caa8c353bb84ab7e918a3d4dc92cf4a4cbae63be8e2a2a",
    "wave76/review/geometry/extra_min.log": "1d4015c86a5d0b8d21d7c9fe5d44ca91e2795280cfd51577346d1d215ad4c1c2",
    "wave76/review/geometry/single_extra.log": "2441c1a58856dc2620693f619fbd00752a1fcfbc97a32b59fdd2b14f45a2d4e7",
    "wave76/review/geometry/t05.log": "87b81ddecb11923333b5a8b52e15a33dca665c55788276eb7593dd121fb60bd5",
    "wave76/review/geometry/t06.log": "d33f99ddf8d5163f2c7788ffd4fe25c9de928c3d5c1117a0320ec507a807695b",
    "wave76/review/geometry/t07.log": "b222a649842f81fd916c6d87a61c1981347ac3bd7640167f7f58510fd257a0eb",
    "wave76/review/issue3/REVIEW.md": "949ad880b5d0d1b344bd87b0656b442d72b0e3d4045840d607888f8b6a7f3fbd",
    "wave76/review/issue3/check_d1_known_charges.py": "55717e712d67c7140e11159b531e290e122a2a32679fd8a0017d414696f9a3dd",
    "wave76/review/issue3/check_public_direct_samples.py": "38c2c505d4d55019bf6d3becc03b73d9b7b1424ebf1b46ad672e4708626045e6",
    "wave76/review/issue3/check_public_s17_summary.py": "b4f22859342e67e81f1f3b224359e2603d886d93b7c9062dabefb9e80fdcc8cb",
    "wave76/review/issue3/d1_known_charges.log": "2788b37a0e2c350a8c6f6218e1cb7962da6b058124f26eb05b7ca4efb33c80e0",
    "wave76/review/issue3/d1_known_order_census.cpp": "66935a464a86567a3f71728d19c740e1f874a773f98c9eacff6c245d2f348a76",
    "wave76/review/issue3/public_direct_samples.log": "9de303d241cbc7c66b45f830fa2030e70a70f967bd1234e07221f568f9015403",
    "wave76/review/issue3/s17_summary.log": "5a0c61d7c7c02b32d870602d9d9ff1a00603b3daf2236a4d5365c2cf05dc4238",
    "wave76/review/issue3/t08_full_gmp.log": "8c90bbcd2dbe17b8158e810ef7706a31cd5f7648a898989601fcdd1de796eed6",
    "wave76/review/issue3/t08_structural.log": "3c402aa4423ad17b34b50a0dd72768d71f3e4d66d35a37d8752ba219cb3271bb",
    "wave76/review/rank/REVIEW.md": "9ad2f1722565f182abde606bd43ca3bf7e5fe8fe3da29783e3bfa21e16887057",
    "wave76/review/rank/centering-independent.log": "09f828370238cd7efb70fd09f5a454b430b1515ace56b22a5d1cecbd1afd1bbf",
    "wave76/review/rank/check_centering_independent.py": "f1c2c12d3d2dd9203a3cffb20555ccb0238637f0cf29dfe08826091e29d61168",
    "wave76/review/rank/check_m2_additional_profiles.py": "67d7ec54b5abe0c6ff40dc92a94231857cc1c3dcfefd730fb89917fb32deee9f",
    "wave76/review/rank/check_rank_projective.py": "436b37484aae970bfde7ee7be0406e38c7d43df628d6dd2c77cd5fc8d231c831",
    "wave76/review/rank/check_split_survivors.py": "ba03a488e46fb74558dfee6826cbbfeccd9aa1100266b96afe5d3620187811a6",
    "wave76/review/rank/m2-additional-profiles.log": "30849440dc4ea1ca794f71d5bac5e3492331c0a71ff815f63e4158cafd205111",
    "wave76/review/rank/m2-split-survivors.log": "9eb3fc944d3afdeafab9667f625661a83e0f3c76c1b721958ff48c608e3ce062",
    "wave76/review/rank/m2-support-complete.log": "5155c44b2a0e8253e1205157057d3a145fa29a6c19fe0e40a3476aad0846c868",
    "wave76/review/rank/m2-support-diagnostic.log": "e62e04067621912853f38e6cd89789452f14a38aa6303ce260b9cd6a4dfbcafa",
    "wave76/review/rank/m2-support-ledger.json": "9e55d4d55eb1162d1ea65fc767d241f61c4e2196c7716a46bb6f32da4ea9e31b",
    "wave76/review/rank/m2_support_complete.py": "4deaaa94f7f9163565ece4f0c42ae8664d42e21ca6870310bc244b0ec26d5163",
    "wave76/review/rank/m2_support_diagnostic.py": "121d3c49af0c93ba073a805cedac6298b5a69bdeb27d41b2f55fe7ebc875b602",
    "wave76/review/rank/projective-independent.log": "90b17bd7d2f5794dd1802d75f9c794b41583c522829af5eaa7f6db68231bdc98",
    "wave76/review/rank/t02-live.log": "48d8d9f8e1eee5dbd4efb6fbf5048da9d99258451a4dce2e937d9a1889ef341e",
    "wave76/review/rank/t03-live.log": "30f0011ea58297e840f54fe2bddccbd0a4d3f7befd8d259166368fe084f61d6f",
    "wave76/review/root/GATE_REVIEW.md": "575d4b51fa80d4c004f83164836a75495e41787229a167843df775ccea1144cf",
    "wave76/review/root/check_gate_contract.py": "6e6a315b118a4f84da7426017757e05348be872982bd74ea1ebf6632d487b819",
    "wave76/review/root/gate_contract.log": "7191a2bad24baaffb07eee9d1271ef0e1bc06ae4d8989ecf3e907ac298f50e4d",
    "wave76/review/root/input.log": "19fa7d4469fbf71c3e41a28050dade87d0cfb8564df4977c74b797e948d79511",
    "wave76/review/root/no_preflight_flag.log": "226068ffc03da4f0675dd22c9128c3f97643f0563c598553493e79536e795f8f",
    "wave76/review/root/preflight.log": "2bea8cb039448c649a91d19634d36d003dfd7523e5b301415df329a7314c7902",
    "wave76/review/root/verify_input.py": "d7412455e2d1aee5e9714bd30caab5a2aea9bb6d255949b3a2b5d6b82174b717",
    "wave76/review/tail/REVIEW.md": "e31f211b3a6712ad18635b7aeecf6f678c11921ae7d162ab94ee4f6fcdb38505",
    "wave76/review/tail/compare.log": "0139be9a1c9a3f6a419b812c48f7425b00b1358dca8b6a12056cc62fa2ab8ae8",
    "wave76/review/tail/independent.log": "863a261f6bc5489740d79514093f3c1c2c5d0cb26a172deb185bde907451f0dd",
    "wave76/review/tail/original.log": "553c4be983088dd4e37bee627164e0f414ddc02c4133190c8cbea45804533deb",
    "wave76/review/tail/verify_crt_and_compare.py": "f362f2f3d02ac946cba69037a4cd847b398e80ae4cbdc674cf9dce651907330d",
    "wave76/review/tail/verify_tail_independent.py": "c0eca33d2860707c8223ef99627ee34b07c85649a4f544be02444b2ccc341e8e",
}


def fail(msg):
    raise ValueError(msg)


def sha256_bytes(data):
    return hashlib.sha256(data).hexdigest()


def verify_repo_and_pins(repo_dir):
    head = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=str(repo_dir), text=True).strip()
    if head != EXPECTED_HEAD:
        fail(f"Repo HEAD mismatch: {head} != {EXPECTED_HEAD}")
    dirty = subprocess.check_output(["git", "status", "--porcelain"], cwd=str(repo_dir), text=True).strip()
    if dirty:
        fail("Repo working tree is not clean")
    base = repo_dir.joinpath(SUBDIR)
    for rel, want in TRANSITIVE_PINS.items():
        fp = base.joinpath(rel)
        if not fp.is_file():
            fail(f"Missing pinned file: {rel}")
        raw = fp.read_bytes()
        if b"\r" in raw:
            fail(f"CR/CRLF in pinned file: {rel}")
        if sha256_bytes(raw) != want:
            fail(f"Pin mismatch for {rel}")
    return len(TRANSITIVE_PINS)


def is_safe_posix(name):
    if not name or name.startswith("/") or "\\" in name or name.endswith("/"):
        return False
    parts = name.split("/")
    for part in parts:
        if part in ("", ".", ".."):
            return False
    if "__pycache__" in parts or name.endswith(".pyc") or name.endswith(".pyo"):
        return False
    return True


def verify_zip_and_dir(zip_path, expected_zip_sha=None, pkg_dir=None, expected_entries=14):
    zsha = sha256_bytes(pathlib.Path(zip_path).read_bytes())
    if expected_zip_sha and zsha != expected_zip_sha:
        fail(f"ZIP SHA-256 mismatch: {zsha} != {expected_zip_sha}")
    zf = zipfile.ZipFile(zip_path, "r")
    try:
        bad = zf.testzip()
        if bad is not None:
            fail(f"Corrupt ZIP CRC on {bad}")
        infos = zf.infolist()
        if expected_entries is not None and len(infos) != expected_entries:
            fail(f"Entry count mismatch: {len(infos)} != {expected_entries}")
        seen = set()
        zip_map = {}
        for info in infos:
            name = info.filename
            if not is_safe_posix(name):
                fail(f"Unsafe or forbidden ZIP path: {name}")
            if name in seen:
                fail(f"Duplicate ZIP entry: {name}")
            seen.add(name)
            mode = (info.external_attr >> 16) & 0o170000
            if mode not in (0, stat.S_IFREG):
                fail(f"Non-regular file mode in ZIP: {name}")
            zip_map[name] = zf.read(name)
    finally:
        zf.close()

    if "SHA256SUMS.txt" not in zip_map:
        fail("Missing SHA256SUMS.txt")
    sums_raw = zip_map["SHA256SUMS.txt"]
    if b"\r" in sums_raw:
        fail("CR/CRLF in SHA256SUMS.txt")
    manifest = {}
    for line in sums_raw.decode("utf-8").splitlines():
        if not line.strip():
            continue
        if "  " not in line:
            fail("Malformed SHA256SUMS line")
        digest, path = line.split("  ", 1)
        if len(digest) != 64 or not all(c in "0123456789abcdef" for c in digest):
            fail("Invalid hex digest")
        if path in manifest or not is_safe_posix(path):
            fail("Invalid or duplicate manifest row")
        manifest[path] = digest
    if set(manifest.keys()) != set(zip_map.keys()) - {"SHA256SUMS.txt"}:
        fail("SHA256SUMS.txt is not bijective with ZIP contents")
    for path, digest in manifest.items():
        if sha256_bytes(zip_map[path]) != digest:
            fail(f"Manifest SHA-256 mismatch for {path}")

    if pkg_dir is not None:
        pd = pathlib.Path(pkg_dir).resolve()
        disk_map = {}
        for p in sorted(pd.rglob("*")):
            if p.is_symlink():
                fail(f"Symlink in pkg_dir: {p}")
            if p.is_dir():
                if not any(p.iterdir()):
                    fail(f"Empty directory in pkg_dir: {p}")
                continue
            if not p.is_file():
                fail(f"Special non-file entry in pkg_dir: {p}")
            rel = p.relative_to(pd).as_posix()
            if not is_safe_posix(rel):
                fail(f"Unsafe or forbidden file on disk: {rel}")
            disk_map[rel] = p.read_bytes()
        if disk_map != zip_map:
            fail("Extracted pkg_dir bytes do not match ZIP")
    return zsha, len(zip_map)


def run_neg_tamper_tests():
    def build_zip(path, entries):
        zf = zipfile.ZipFile(path, "w", compression=zipfile.ZIP_DEFLATED)
        try:
            for name, data, ext_attr in entries:
                zi = zipfile.ZipInfo(name)
                zi.date_time = (2026, 12, 29, 0, 0, 0)
                if ext_attr is not None:
                    zi.external_attr = ext_attr
                zf.writestr(zi, data)
        finally:
            zf.close()

    b = b"print(1)\n"
    s = sha256_bytes(b)
    m = (s + "  a.py\n").encode("utf-8")
    cases = [
        ("01_bad_zip_sha", [("a.py", b, None), ("SHA256SUMS.txt", m, None)], "0" * 64, 2),
        ("02_wrong_count", [("a.py", b, None), ("SHA256SUMS.txt", m, None)], None, 3),
        ("03_missing_sums", [("a.py", b, None)], None, 1),
        ("04_dotdot", [("../a.py", b, None), ("SHA256SUMS.txt", m, None)], None, 2),
        ("05_abs", [("/a.py", b, None), ("SHA256SUMS.txt", m, None)], None, 2),
        ("06_backslash", [("sub\\a.py", b, None), ("SHA256SUMS.txt", m, None)], None, 2),
        ("07_dir", [("sub/", b"", None), ("SHA256SUMS.txt", b"", None)], None, 2),
        ("08_dup", [("a.py", b, None), ("a.py", b, None), ("SHA256SUMS.txt", m, None)], None, 3),
        ("09_symlink", [("a.py", b, stat.S_IFLNK << 16), ("SHA256SUMS.txt", m, None)], None, 2),
        ("10_pyc", [("a.pyc", b"x", None), ("SHA256SUMS.txt", (sha256_bytes(b"x") + "  a.pyc\n").encode("utf-8"), None)], None, 2),
        ("11_bad_hex", [("a.py", b, None), ("SHA256SUMS.txt", b"zzzz  a.py\n", None)], None, 2),
        ("12_dup_row", [("a.py", b, None), ("SHA256SUMS.txt", m + m, None)], None, 2),
        ("13_extra_row", [("a.py", b, None), ("SHA256SUMS.txt", m + (s + "  b.py\n").encode("utf-8"), None)], None, 2),
        ("14_missing_row", [("a.py", b, None), ("b.py", b, None), ("SHA256SUMS.txt", m, None)], None, 3),
        ("15_wrong_digest", [("a.py", b"print(2)\n", None), ("SHA256SUMS.txt", m, None)], None, 2),
        ("16_crlf", [("a.py", b, None), ("SHA256SUMS.txt", (s + "  a.py\r\n").encode("utf-8"), None)], None, 2),
        ("17_bad_sep", [("a.py", b, None), ("SHA256SUMS.txt", (s + " a.py\n").encode("utf-8"), None)], None, 2),
    ]
    passed = 0
    with tempfile.TemporaryDirectory() as td:
        for label, entries, exp_sha, exp_n in cases:
            zp = pathlib.Path(td).joinpath(label + ".zip")
            build_zip(zp, entries)
            rejected = False
            try:
                verify_zip_and_dir(zp, expected_zip_sha=exp_sha, pkg_dir=None, expected_entries=exp_n)
            except ValueError:
                rejected = True
            if not rejected:
                fail(f"Negative test failed to reject: {label}")
            passed += 1
    return passed


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--repo-dir", default=os.environ.get("ERDOS_REPO_DIR", "/tmp/repo_w77"))
    ap.add_argument("--zip-path", required=True)
    ap.add_argument("--expected-zip-sha256", required=True)
    ap.add_argument("--pkg-dir", required=True)
    ap.add_argument("--expected-entries", type=int, default=14)
    ap.add_argument("--run-neg-tests", action="store_true")
    ap.add_argument("--dispatch-gate", action="store_true")
    ap.add_argument("--run-heavy-t02", action="store_true")
    ap.add_argument("--run-50m", action="store_true")
    args = ap.parse_args()

    n_pins = verify_repo_and_pins(pathlib.Path(args.repo_dir).resolve())
    print(f"PASS TRANSITIVE_PINS: {n_pins}/{n_pins} match clean HEAD={EXPECTED_HEAD}")
    zsha, n_entries = verify_zip_and_dir(args.zip_path, args.expected_zip_sha256, args.pkg_dir, args.expected_entries)
    print(f"PASS ZIP_AND_MANIFEST: sha256={zsha} entries={n_entries}")
    if args.run_neg_tests:
        n_neg = run_neg_tamper_tests()
        print(f"PASS NEG_TAMPER_TESTS: {n_neg}/{n_neg} rejected")
    if args.dispatch_gate:
        gate = pathlib.Path(args.pkg_dir).resolve().joinpath("04_json_gate_and_synthesis", "run_w77_unified_gate.py")
        cmd = [
            sys.executable, "-B", "-O", str(gate),
            "--pkg-dir", str(pathlib.Path(args.pkg_dir).resolve()),
            "--repo-dir", str(pathlib.Path(args.repo_dir).resolve()),
            "--external-preflight-passed",
        ]
        if args.run_heavy_t02:
            cmd.append("--run-heavy-t02")
        if args.run_50m:
            cmd.append("--run-50m")
        proc = subprocess.run(cmd)
        if proc.returncode != 0:
            raise SystemExit(proc.returncode)


if __name__ == "__main__":
    main()
