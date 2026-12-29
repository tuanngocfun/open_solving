"""Standalone external preflight verifier for Wave 86 (AST 0/0/0, 970 pins, 17 neg controls)."""
import argparse
import ast
import hashlib
import json
import os
import shutil
import subprocess
import sys
import tempfile
import zipfile

EXPECTED_REPO_HEAD = "a433e534a5a64e7676dff765343410f8248e9124"
EXPECTED_GATE_LABEL = "W86_UNIFIED_GATE_AUDIT_ALL_TRACKS"
BASE_REL = "erdos-203/astra63-frontier/waves48-63-audit-notes"
REQUIRED_ENTRIES = (
    "W86_SYNTHESIS_AND_PROOFS.md",
    "WAVES_48_TO_86_DELTA_LEDGER.json",
    "external_preflight_w86.py",
    "run_w86_unified_gate.py",
    "w86_gate_validator.py",
    "w86_pins_cache.json",
    "w86_t01_ge100_block_promotions_12.py",
    "w86_t02_noncartesian_triples_and_packing.py",
    "w86_t03_directional_residual_tail_and_fixes.py",
    "w86_t04_ap_duplicate_label_and_regressions.py",
    "w86_t05_roots_74_4_0_and_canonical.py",
    "w86_t06_provenance_and_w85_manifests.py",
    "w86_t07_certs_schema_and_governance.py",
    "w86_t08_gate_selftest.py",
    "w86_t09_cross_track_reconciler.py",
)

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
    "wave77/review/SHA256SUMS.txt": "f902e67464d96470770c2fef8144af58994d6ade868ef361a503a3a8e9f87f4e",
    "wave77/review/VERDICT.md": "91028bfaed081c910491f9ccafc28b743031a67e043fe40cad1ed2e7c615b343",
    "wave77/review/bridge/REVIEW.md": "0c79e01c904ca8ba94fe10cc348c230c8c24f1bc21392ac451b859f3a4a13533",
    "wave77/review/bridge/arbitrary_cd.log": "6f5e08391856e78452192925e0208aa45a2f0ecf3aaee0ea53dc816bb315d3e1",
    "wave77/review/bridge/check_arbitrary_cd.py": "56fbfafad07212f4625bfd370f6471091528c802a915ebd516032bd10b42dd41",
    "wave77/review/bridge/check_projection_relaxed.py": "58193e08e748d6a1fdc22ee3b25e879fcffc8161580f25858e3ff843f66f5cc4",
    "wave77/review/bridge/independent_four.log": "72206a39056ba80bd30894286701d45caf94e2e928d66ff1640f5d9ae35305a9",
    "wave77/review/bridge/t05-live.log": "0a852278a33dbb2bc14dfe0197ecf639e93169f392af0f5d0d8bcca272825951",
    "wave77/review/council/arbitrary_cd_replay.log": "6f5e08391856e78452192925e0208aa45a2f0ecf3aaee0ea53dc816bb315d3e1",
    "wave77/review/council/check_graph_witnesses.py": "3b8fc6e3faf9396152d9bfec6fb5d62c623826e62c70dbddd8d59a417c581a87",
    "wave77/review/council/four_replay.log": "e354302753beaeb9a8e893928d6b655f52855062276b74e5db04da2cf7d9a668",
    "wave77/review/council/lifts.md": "23f199b55ad9b7c960fd949d22f914dbd57c00f9904fa6c24610ccbb94c91b8b",
    "wave77/review/council/retained_replay.log": "473a0eecc5a40f3966c5cca512a781f0cbc480c9f882f6436bc72e610825dc2a",
    "wave77/review/council/strict_replay.log": "33c5bc10f13883c60c21a708ee39afbb2c1692a24f22fa8b8d7d578db8941070",
    "wave77/review/council/three_replay.log": "491846251bbb5897a4a86bcd87fe6973be1a0e4e906e4d93e8af860be3035117",
    "wave77/review/council/witnesses.log": "ac47e878d9fd47e05abdef7dd585c5e607fa29045134a40fc4fd04cd18813d54",
    "wave77/review/finite/REVIEW.md": "c6663446111da5c9f61523da081e8075aca3b381e92c714357d2c6df6ea5dc3b",
    "wave77/review/finite/check_public_s19_gap_sample.py": "13e82e4a0540cbe931dfb14d65b2278f9c091cd496f535511f754c4768478f81",
    "wave77/review/finite/check_w77_track_contract.py": "db144dfc6dc2cdad9c4c5cc1dad0045b7ca13a3c3111e424adbfa90c7e3399c8",
    "wave77/review/finite/contract.log": "9097f242a8c6316c70046b0446251d702561263ac482e74ad72f03d4fdc689d5",
    "wave77/review/finite/public_s19_gap_sample.log": "21c87b60baf3d37fcb63c1ff6d3ad914c3bd32ceb18f2e7446b77ce3b8095767",
    "wave77/review/finite/public_s19_gap_sample2.log": "0be3ac8101a7534da344f2dfc2787691a0d74df876f93647f9304fc89fcf1819",
    "wave77/review/finite/t06.log": "aaa0fcfa88ead6d304e36584d1c06378a0545b2636a6a06f51fd20ed4ab03316",
    "wave77/review/finite/t06.time": "5912d2c35569ba8448891c24a3253d595fc8b4dd3a1f43f15b6bfcdc68066c36",
    "wave77/review/finite/t07.log": "1288d9f0a29be7d386f253895f75bba0595179bfc29b10d1359b7b22c5930af4",
    "wave77/review/finite/t07.time": "4b513623087ce4c62335cc3f8f373fc8497cae75818d880132b2c33b2fb12c0d",
    "wave77/review/finite/t08-live.log": "4e4f56d6ffa0440a9c92cf9c6cc3f3d67ee743ce4f34fb083b104710aa4afc2d",
    "wave77/review/finite/t08-live.time": "cd5e2a893803baf81ccaa5a193c0bbc571ebdc82fd5137af16b8b9153cdc80a0",
    "wave77/review/finite/t08.log": "933cc248fe0d405316058c07fb574e96b6258e957942d5d4db4466a716cabda9",
    "wave77/review/finite/t08.time": "72e5a4b75997dc88b27f7cabdf3669dba9b6a59fa89d74fea6421f07db947e63",
    "wave77/review/lift/REVIEW.md": "9cdb6860ced2d05ff846af553e980edb81de209becfe046a97d08e7a75f578f4",
    "wave77/review/lift/check_four_extra_landscape.py": "b23be6e670b4fe9793d870c6f95f614bb2667715fce7762b80f0021d0f079b3a",
    "wave77/review/lift/check_lift_independent.py": "31cd94ca01df8ac5ea89237597e6fee0e9a40ed48dbe1996e180f1360e790e3f",
    "wave77/review/lift/check_three_extra_exception.py": "22e846301d523c7dd927b70f41df3a21c76fb02f14232c42e6436e387ada4c38",
    "wave77/review/lift/four_extra_landscape.log": "e354302753beaeb9a8e893928d6b655f52855062276b74e5db04da2cf7d9a668",
    "wave77/review/lift/four_witness_direct.log": "3efdec9ad8c63f1b9d83e99c01ac5440c97e16bdd8bc296eb88e98c7ddc50bc4",
    "wave77/review/lift/independent.log": "33c5bc10f13883c60c21a708ee39afbb2c1692a24f22fa8b8d7d578db8941070",
    "wave77/review/lift/t04-live.log": "f43eef7e42cebf7c711ec2dee8c5c0d92984235f8cfbf74de0e07c473c21964e",
    "wave77/review/lift/three_extra_exception.log": "491846251bbb5897a4a86bcd87fe6973be1a0e4e906e4d93e8af860be3035117",
    "wave77/review/m2/REVIEW.md": "260dbdb74d565a83a4f1a415b9872778f1c86d76f5b2a94b5dec699c84e22165",
    "wave77/review/m2/check_neg1_independent.py": "bd8253382f606b9f149aade576257c53234619e23ecc908b19192628e829320c",
    "wave77/review/m2/check_zero_branch.py": "3d2220bd93c72774d950037091f5c66d56ea0d5df62f0ca699fd2c867d3c7f09",
    "wave77/review/m2/cover-counts-and-digests.json": "1714b322251fa243dfd9ce9506f055aeae087a9474dcc32b69329d2de7fab592",
    "wave77/review/m2/cover-summary.log": "b380b41aaa56f920c1dd901311d26e7620fcc285c7910a8921bb77862f9596c6",
    "wave77/review/m2/independent-cover.log": "ada68c2e3dba2cf66f44f947c7daa3fd8c6fab010578e775d6a16af778cb00e8",
    "wave77/review/m2/independent_m2_cover.py": "b68cafb9e2efb632a2d9df69f8dca5a1d8b8cf294ca4837ae8b3bb736423fd76",
    "wave77/review/m2/neg1-independent.log": "484f7e8a9c5aef2283519320f32f1192d18b414c19faacbfa0cb7786289bed62",
    "wave77/review/m2/summarize_exact.py": "6bf0574e3c9b72cd51eef0a005c24816da44154bba0ac85662868586b107f2bc",
    "wave77/review/m2/t01-live.log": "6e8764f442db2341af38d48749b6d1c6d55243efe431645e27d44a43f7ce24ef",
    "wave77/review/m2/zero-branch.log": "bd8a78bdd701104bce5d8260ff364c03b2c393e7b5a3b15c759560618ce0971a",
    "wave77/review/residual/REVIEW.md": "608a947ef5f2bf25a73534c4e5d20a9a3abcb729193611b77594f145c4d25323",
    "wave77/review/residual/check_intersection_certificate.py": "7f82ff83d0a88a6ab6601eef8134d5cc946cb74069cba16c8caa3691d7b59643",
    "wave77/review/residual/check_k0_h3_intersection.py": "ea0446d8f0301d749598b3bfb2f18dea8e584281403d41d3988f5d6d9ee4936d",
    "wave77/review/residual/check_residual_independent.py": "a82d46b1665dfe9ebf5d7977c3e7a6394efc71857dcc0aa5ed663d9194b59886",
    "wave77/review/residual/check_small_k0_f.py": "6468563234eb6ac71c09210747b93aa6d16b3e59c135263ada3bb1488f2b010f",
    "wave77/review/residual/factor-square-roots.log": "c92bfc1563db41a4f81fbad23c19c4fe65acd84d5199f878d94d5211acfa3d98",
    "wave77/review/residual/factor_square_roots.py": "30ed705f7cd380b37d91a5f69b026c915cfa05edb0479d9208dbbfa0643f51fd",
    "wave77/review/residual/finite-branches-live.json": "01a4713edce3cfa1226a5a7fc86d7a65b172f19ab789a80737cd18540a9da726",
    "wave77/review/residual/intersection-certificate.log": "14e4f80e696c0b65cfceee784325fcb4f42356cc147f2e5009f59d02e5c5468e",
    "wave77/review/residual/k0-intersection.log": "ec33ec55be9341ba06c3b81d23644c8de49d6cec05bca49a5188876b60745e35",
    "wave77/review/residual/residual-independent.log": "5ea000371404bc6b046c0eefc65963b63fa9f6f03499a642c6dbf52fcd0bce66",
    "wave77/review/residual/small-k0-f.log": "6df8f19907a1336322002f93777510991cee87b467da7c709c12be00fa3fb30a",
    "wave77/review/root/GATE_REVIEW.md": "166833026353954bd45af7747d7e9666a801dcf417153e32a5d87c69fb76476d",
    "wave77/review/root/actual_gate_mock.log": "732a5b8eff62c882741d7940ca9c848d2de9d44259b649ff74f69da733e1b1a7",
    "wave77/review/root/check_actual_gate.py": "db285a2e907992d62728d75ebc82532c8f53dcab77813b11714e6eaca2a98dd9",
    "wave77/review/root/input.log": "fdc3c06f66bce265b99528225872d9804fb2a7009b8d1d7ad133f243619eddcc",
    "wave77/review/root/preflight.log": "147a6fa0d9cf46b2e640be70454b2bfa56d6388e80e23fd786da9dadfcd12445",
    "wave77/review/root/selftest.log": "f8e9d99c36fa1da58bc6a3e788a56341169250b4087d987d7380ea9c7e0094b4",
    "wave77/review/root/verify_input.py": "ee4aca7f2176e58b4a674c88eb2ac78d7b786010b261b2eb2cbbbdf82104a564",
    "wave77/review/tail/REVIEW.md": "48b51eb36ee972e168631c05550e70147af305f4573236993ff5381b5945bde4",
    "wave77/review/tail/capacity-1024.tsv": "183c2c6fbc64b6e8cb75077245e37646c3aa4120b591b8bfd0143152993d50e3",
    "wave77/review/tail/compare-512.log": "977420b0fdbc3954d431095245d6ad7339c05dc21cc98fb0ee23b19e4b5274c7",
    "wave77/review/tail/compare_512.py": "0c6b1f4901618e557ed2c37b328cdaaf64a7aef7d242f7733b5bbd261aa4482f",
    "wave77/review/tail/gmp-time.log": "b30ef733a2d3f6861854c9687adecf801c0457e30e9a53c98914de68d15f018e",
    "wave77/review/tail/independent-512.log": "7e774fab94a2e48ee5b10e1e62380bf1304e38bc4fec35f1edfb685ad4d3588c",
    "wave77/review/tail/m6-optimum.log": "33976b86b82ae80ee7c93edad002f1acf23098c90c467b95636fd32f13d2efc5",
    "wave77/review/tail/original.log": "4bf8eafd6b6f5df7ebdb98a1a1ed2a641b607e4946bb44708321ba0b40157643",
    "wave77/review/tail/primitive_capacity_gmp.cpp": "586371e9b3700f924843e0870c21aace89c3379566ed8799cdcea8f38cafa393",
    "wave77/review/tail/verify_m6_optimum.py": "f8e59caeefc1c8b8624c648f48c96c03f1625b4eae4cf23b0d85576921c73dbb",
    "wave77/review/tail/verify_tail_independent.py": "e446b1111fb0ef9351bccd45d16c5ff60f91f4b091e7c76cf466e777c929ff72",
    "wave77/review/tail/verify_wide_capacity.py": "77ecc3c455406bae1297b90417c16af95682cd8115878179036cef3c122d226a",
    "wave77/review/tail/wide-bounds.log": "b32e61ea7cf49d9a3821a65b0c6ffe15f0bad266e4977c719b7ada770f05d29e",
    "wave78/review/SHA256SUMS.txt": "530fe650fe3ff391efdb8f9d069e09fc33649d5718e0d51668fc64efc618b8da",
    "wave78/review/VERDICT.md": "6dd1bd3dcff83c6e40efb930edc9b3e4d8e042ad24e96321e486489831886758",
    "wave78/review/certs/REVIEW.md": "b4f83f0eca4eeb3319766c5be7f3ef5b52466da5809e00fd9a186c80a19581d5",
    "wave78/review/certs/live-original.stderr": "e87dfd7975d1a058986e92b76afe48d03e6289b99f214503d14be215efb76371",
    "wave78/review/certs/source-validator-metadata.log": "032029cb35d684e69722bdd92381d93ad072d995e7eb857fca8d9d4b8e307e6c",
    "wave78/review/certs/strict_replay.log": "adf3e4309ca25430e0583f6d6c6386802b630f24e4e34c72389a04a0d7f1b528",
    "wave78/review/certs/strict_replay.py": "3e2c373acee64d582c60301a946f7f723d83427b45172f70a518eb0993818586",
    "wave78/review/council/ROOT_SCOPE.md": "0763b67cc0c352943ac868e177264533c5703ccde3567dd85e709ca3287209ea",
    "wave78/review/finite/REVIEW.md": "36c7be5d038d83fe2e1eb65df81b5b3ceb2ca017e73d3d59d26f6483e13968da",
    "wave78/review/finite/audit_full_results.py": "f102fd8c7310948c1d462ed3cb96fc4e56fc960693687d48f020ae521aec4b24",
    "wave78/review/finite/independent-all85-charges.json": "f6dc899d7ccd41184994dc0dfe785194d7c15876c1f16c3298b31a19df3fe11c",
    "wave78/review/finite/independent-all85-summary.json": "2e3ef2631c7e20e0fdc0087916d759485e1fec4d0da57e7ac644a27b5f179bfa",
    "wave78/review/finite/independent-all85.tsv": "9e3cb94773ad42a92730c388c0a2407016030c61b035dfdee1c995936b1afcb6",
    "wave78/review/finite/independent_public_gap.cpp": "873c996dd376f53330b1e9b266717da897313e523c4671a9d0d34e89df34b5bd",
    "wave78/review/finite/negative-tests.json": "538c8cf55799102101a89a1745aa4f1632ac4ecef0188e00330118c5e6d9e40f",
    "wave78/review/finite/negative_tests.py": "da396057fd68d03feaad7a1451345eba1eb450a9d9031de328bd3bb5c4035c58",
    "wave78/review/finite/public_gap_census.json": "db7230d5ec0ab5c45a464bad5686e92fd94fa159dfa56cfdd40566c25517fc60",
    "wave78/review/finite/public_gap_keys.py": "98bc60142d8439afbbc34c64a4a6f3a8a6872cbf5da479f0cb62389541f3ee34",
    "wave78/review/finite/t07-live.json": "89b7bc63d2875db5489466429d55d4dcd369061f99e587a4388471e6600bf661",
    "wave78/review/finite/verify_independent_charges.py": "c393c939f15bb47022599956deace630821628b374afd6643ce1ef117e482156",
    "wave78/review/gate/REVIEW.md": "7e7837f252f2d475b715cd34be87b31cfbe434a595d3bf153b0bde05a1052175",
    "wave78/review/gate/check_track_logs.py": "0bdb4a7e8bfb7f0724ba120b5786138a68cd6292152ba68c549161ff6367e0dc",
    "wave78/review/gate/preflight.json": "aa7e17e60d5f4a0542094e2415b4a50b00043f35059ddab1243dacdd01edaeda",
    "wave78/review/gate/production_contract.json": "2ec195e287ea515e73fcbb5fd4b4fcf2826ab740066f91b3376974dc958ba0dc",
    "wave78/review/gate/selftest.json": "40052af622921dc6e82912fb2152050d310e55a921d3f7a32096f29cff0ab3e4",
    "wave78/review/gate/test_production_contract.py": "5949659248eda565907316f79af331d178448b110e3505d7f28a414a3cd5aa17",
    "wave78/review/gate/track_log_validation.json": "4d1b7e6925f3f7c65e756a9d0bd8e60ab48d256617474a9dc687a14e038576e2",
    "wave78/review/h3a/REVIEW.md": "86f9ee133bcd9f6c3077e67f1e31a12725a2af1df9fec6d5ac0b98f7e7d4e51f",
    "wave78/review/h3a/SHA256SUMS.txt": "407dbbfcdae8da1c8123728228fd6d0c77a33855b97b9b2051f3ef1b51bbe4c2",
    "wave78/review/h3a/all-k0.json": "a79fc50909ca7875939435e549362908e575d35ea46094377142070cc889933f",
    "wave78/review/h3a/check_all_k0.py": "48fc05466039b5c4335aeefbc61d09ddd6279ff0c2e2291c500f41e36aed3c35",
    "wave78/review/h3a/check_k0_residual_roots.py": "93f6f5554298a01b064463f4bb0aae01e2d8c23a619cbe4fccf03b0aa7e81218",
    "wave78/review/h3a/check_k0_subbranch_finite.py": "262c6b376b2acf77cd43ed7afdc498b5d377dabea6d63f20c0d20e87b50e00f2",
    "wave78/review/h3a/check_m_neg1.py": "015b69964f8eaa207c42155cca3b0e2ceab41b95df9b29a47afdee570927d131",
    "wave78/review/h3a/check_neg1_finite.py": "75c8b7f761355c359a74823e438b9e374ce869c50fde6d83caf71c12f483deab",
    "wave78/review/h3a/check_neg1_generic_w8.py": "5741c0448c59e612c1911d3877570e432d650fc11024d151602c3b4b507a1e9c",
    "wave78/review/h3a/check_unreduced.py": "f710a80d3a71f650522d6710be8befc163806e0c27ba634e0dfe6bb173a76992",
    "wave78/review/h3a/combined.log": "dbc17cd419cf0af9a901d3a33e4839650264195eafa5c865e824b8f471364981",
    "wave78/review/h3a/exception-primes.json": "679753de11655dd68285b9119df0934347487d059e9fdbc02ddd042646c7a71d",
    "wave78/review/h3a/k0-roots.json": "08373602ad30a792950383cd458c0906ad4e5bf60ad6d3ffa4593f1794810aae",
    "wave78/review/h3a/k0-subbranch-finite.json": "b2711f1e17174a56bba981129c897e9d22cf430ad3b1b0c01d8a9c34c24511f7",
    "wave78/review/h3a/m-neg1.json": "2f3ccf78bd227d643810828063d63f6b09626129dbea6d180dfe84152501f133",
    "wave78/review/h3a/neg1-finite.json": "227be68ce39d454ac92fd74e62b8a03e6b824e6d3fd19427bae61bdcc730b343",
    "wave78/review/h3a/neg1-w8.json": "64897c71d8c618d92904f26a6b8caf3e40524d8ba090c2a1e62a130cecd76c65",
    "wave78/review/h3a/t01-live.json": "b62a72befb31ddc00dde999cf5bb99ab8647a05d3d9712accb55cfab3cde6be3",
    "wave78/review/h3a/unreduced.json": "1be32e0392311a2a34b9e0219952a79a818d55a446c5ca4c876c957a0280e433",
    "wave78/review/h3a/validate_combined.py": "fc1b742d1525f607fd9c01109bc6034aad8654da2f2339e1cf8243b1a565c027",
    "wave78/review/h3a/verify_exception_primes.py": "75365314e5575f0b8a708d9e68691f37b4b84ac8164129e7ca4fbe134877b56f",
    "wave78/review/h3b/COUNCIL_H3A.md": "1a51db91b63bd350cc395e75457cf4d07a215d53efae6d6a85ba2843f34c3de6",
    "wave78/review/h3b/REVIEW.md": "f7f18a0d8739b1a585ac45c23cab4b5bdf2e207fbf31ee0bd6b9506815b9173c",
    "wave78/review/h3b/exhaustive_q17.json": "04cab802b1574e8dfacc47bb38380532ec324a843c04d37c9121d58c113be8c5",
    "wave78/review/h3b/exhaustive_q17.py": "77796e894078659a741bd9bc7c9cd0da03bf5f4e95256256874f0a69b1bd3ad9",
    "wave78/review/h3b/rank_drop_resultants.json": "ee65bb0f9264c7085dc938bcbe8a4d31f2b627b103d386bc61c6ee0d6e8da96a",
    "wave78/review/h3b/rank_drop_resultants.py": "4c931e7627d17bf9870582e511ebf0609d9916ea789f4ddf541f084e7290d7f2",
    "wave78/review/h3b/t02.json": "bd2fb0974842089898db24a76753eee15fbfbb454f1e6013ba0b92bee8dbc196",
    "wave78/review/lifts_tail/REVIEW.md": "19239fff2bdefef2fc9b0cc267db4fa26201ba853c6664f5a681eae0f29e0b7d",
    "wave78/review/lifts_tail/explore_remaining.py": "fb02a46c2ea4536e4ca650a2ed161b0624f53d884efb6ce48a7494239bd710b2",
    "wave78/review/lifts_tail/novel.log": "00aeb08da228b16067debe70b416d01a07f2ee0e6e106c3d2ba01d0782cf73b4",
    "wave78/review/lifts_tail/remaining.log": "5ec9d157dd54f8fd6dfa9e9f6b31d60311e15c32e89714b049fc3e8fff8af7f7",
    "wave78/review/lifts_tail/t05.log": "8db2d7f543c44caf048015fb06dfe45e181a8fe820cf321ba0f5d7e326f80fea",
    "wave78/review/lifts_tail/t06.log": "006d2d45a1393a33193902014b39114fff75408762a33c63f68be6b2a18055e7",
    "wave78/review/lifts_tail/verify_novel.py": "ed04b4d754136eee73770c2d30ffe5455b5fb696f699fe1c84163cf3740f8076",
    "wave78/review/local/REVIEW.md": "9051d32ada038c55b257f04739458ee4ad53a195c64799657b1ec124a0402c44",
    "wave78/review/local/T04.json": "5e3166715b27454a6eea7582471a9073ad63a8d03060977951fd2fdb44794c7a",
    "wave78/review/local/check_separating_condition.py": "c4ef7be2e420e59ed20570ed3b7383a277ca3c452b8402974bc2654bcb7c453b",
    "wave78/review/local/check_t03_zero_and_ap.py": "930b82fe91b731b4093fb80910ca1b47e5e095904ec97d74bdd57ba0fbb872f6",
    "wave78/review/local/condition2.err": "da9a5f5d0db620c6551c67d2cd6d29723a30608093b4dbdd549644331e400933",
    "wave78/review/local/condition2.json": "36b010ab76716d4cdbf6ca634ea18add6d971cf58712ea4747dccaa221f6c2bb",
    "wave78/review/local/independent_ap.json": "cb83931765ff84bb09cc46198c816bd1a7e074ddaecf5b7aa2090adfc8fa6cc0",
    "wave78/review/local/independent_ap.py": "11816ab91dbd4ca58122f534b91a70513159651752c4a470f6443672c8fbc64e",
    "wave78/review/local/independent_q13.json": "bcd1cfeae409a0249b3dec47d45abebb65fa42aab0e72d94926dac94354a74ab",
    "wave78/review/local/independent_q13.py": "17408fb7633d8431dcb0f31fb056aa89c54199d6c4e648416260185a86c3aac3",
    "wave78/review/local/independent_slope_digit.json": "259b8762a877f2ee590dc7c3ad3bf2b6b2d54cbbb9b3a4540501e87e2f4e77f9",
    "wave78/review/local/independent_slope_digit.py": "193449e53cf887358faaca2abb873ff733fd975f9981389a99c04bf0593b6871",
    "wave78/review/local/slope_digit_certificate.json": "721b5c5f56e7a46ff5279beba6bbc7d39eb2f68cefdcbb3022af87855e48e64f",
    "wave78/review/local/slope_digit_certificate.py": "eb44e8055aeea2c95585027a286519d4747ab58328a09309ed6cb041f49b9bdc",
    "wave78/review/local/verify_ap_exact_identity.jsonl": "afade5b1b84f5ad4528465c268c4d87fe9b7a3d24055aa8e4a31858280e80578",
    "wave78/review/local/verify_ap_exact_identity.py": "4b9c44d15799b16bedb4798879f4fd21185f70e73b8c75fc61a30029b13a1a3b",
    "wave78/review/local/zero_and_ap.json": "944c865f79f53862a8f3cab9a3912a133e1e2351a5cb4830d83053082cabcbdf",
    "wave79/review/SHA256SUMS.txt": "22ccdc59790eae8006d185d11231e92c516b35963c62bf6c094a4b8314232c91",
    "wave79/review/VERDICT.md": "b8c55d5ea61a101e8a3f0d33d38c308e55c45ee576bd50dde141ffbbc610dbab",
    "wave79/review/certs/REVIEW.md": "178af9975f689a95bb3c341d529ead656810cb8400916a22b9e0bed870ef5e46",
    "wave79/review/certs/audit_cert_payload.py": "1305c13a9475fc47dc1f59bfe2871304749b8343a28676433b65bf016f29ce33",
    "wave79/review/certs/audit_residual_calls.py": "ed8cd980e7f4b13870a48f73b5af46124449274ef59ed816b99fc31122a2ca13",
    "wave79/review/certs/full-independent-replay.json": "8a1b891573531f0d6d0207bec8f1b2547e382cc990d0971cd709436fdc28d998",
    "wave79/review/certs/generated-independent-replay.json": "adf3e4309ca25430e0583f6d6c6386802b630f24e4e34c72389a04a0d7f1b528",
    "wave79/review/certs/regenerated-certificates.json": "2f12827c8fdefe9292fe04ee79ab35619e53df2a180ae7388f9b0a157dc40a96",
    "wave79/review/certs/residual-call-audit.json": "c369c743c46fe0087fe9a4df0bd2d0811c551d92917b5faa32daed9e8ad16d01",
    "wave79/review/certs/schema-replay.json": "2b61b210c5ca3859167776609d464e8349e3c2fa00280ec8d5a1491efcadd03a",
    "wave79/review/certs/shipped-independent-replay.json": "adf3e4309ca25430e0583f6d6c6386802b630f24e4e34c72389a04a0d7f1b528",
    "wave79/review/certs/source-schema-recheck.json": "6ce9c72bb7f9296b9dfb50cccea3f8a957bb802b8d53de353e91305be2fb1a23",
    "wave79/review/certs/source_schema_recheck.py": "6f05b997cf5f16f006a290c7f632fbc52ed16ca839948f21439b3670eab3b4df",
    "wave79/review/certs/t07-live.json": "b96459c71b0d00492472f994a6b73c383df7a827eff74cdc56311b59dcebbf59",
    "wave79/review/council/ROOT_CENTERING.md": "5a29adc4d4269d4fa2d066d7c7440a11924091e6d077abe711d831824e3c0e46",
    "wave79/review/finite/REVIEW.md": "96032317987c20a701f6ca43f92d82d295a91bf4bc350d1798c56ce6480d8a87",
    "wave79/review/finite/census-time.txt": "d6f16ae7d3f7ae1ccdf89dd6a13abe9f8ba27e1cf21a17f378b01e508f1f848a",
    "wave79/review/finite/census_known_orders.cpp": "f729cf3173ea122566ba2ece4673dd533d4d78442ef37cc9caef1a429b49aed5",
    "wave79/review/finite/check_exact_support.py": "081e624a3f7e3d8f1b761b9e8ac501fbf9fc7bab708492e4e77d60ce863684fa",
    "wave79/review/finite/exact_support_certificate.json": "b718c56631c939bb90a1dacd72fd4cccb61227a818d0f2f07138e838fa73d7b2",
    "wave79/review/finite/exact_support_summary.json": "b42ce47cc9b3aef9ad7604cef69a26aa5b847a8aca0b2d6e220196ce11afdd49",
    "wave79/review/finite/known_order_census.tsv": "731217e4484bdc14545513da45020a78d7ddcb2b45b6207bd301e8ca31537d99",
    "wave79/review/finite/support_mutations.json": "aef66f3998aecf39ef26989d3db53b2d0ce69cbf9c3facbe26dcdf36807770b0",
    "wave79/review/finite/t06-live.json": "e9764ca12fbf0d3c9b65b6680ad4a4cbde3e92cca216b1e5c8d8adcb72852500",
    "wave79/review/finite/t09-live.json": "d4745dda2440c5da273f72c3a3c5b72c6f1278b91c47fdae19052b66ce062d4e",
    "wave79/review/finite/test_support_mutations.py": "d77319a8e779457463cbfd935215631eae17b4868f7644f03fef3ef169041839",
    "wave79/review/gate/REVIEW.md": "f27c82d3d3e21b255834f46ffdbb3c3c156a0ca7c44c66d822f721ca8ee5ec94",
    "wave79/review/gate/T08.json": "f162cb246c33fe58c2766383c568d77e615edba5a779dec442efff7bbdada136",
    "wave79/review/gate/contract_regressions.json": "29f494834878177f6eb25de14eaf445ef19a59a1a82a3863c4da111a97d195bd",
    "wave79/review/gate/contract_regressions.py": "2925a1248cd3d5c6dd48b66ebcdbb405c4546136af7cb82e35e7790ba0e27cc5",
    "wave79/review/gate/full_dispatch.json": "e3a81a166f3fdd4f3f50ddc5c5bd2146d38920d5dbfe6d9a1d9bc900e3a9da31",
    "wave79/review/gate/full_dispatch.stderr": "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855",
    "wave79/review/gate/preflight.json": "d40a89991507afc48b39024cb698bfd266e3b81294e727620f8ca2e5c138f556",
    "wave79/review/h3/REVIEW.md": "714a71bafcd66510482245c84182e220b244783881c94d1bc07a5cb89ff7ecc6",
    "wave79/review/h3/SHA256SUMS.txt": "61c40325456d1587e97298ae4d85ad3c4a5bd55bc3752119b210d2d4d8b55c4a",
    "wave79/review/h3/independent_centering_ode.json": "cf70cc72f3f573979698a75f3fe45c092968ace979050e8c513b9c905a543f2d",
    "wave79/review/h3/independent_centering_ode.py": "5318de3b893a67490a2a459cde8b61dcf106be554398260b7038e880316e4e6f",
    "wave79/review/h3/t01-live.json": "72766ca85e3a0460ad58536531ba9960ab9a6490101f7e305c8ad866351c9409",
    "wave79/review/m2/REVIEW.md": "696bcbe9f7fa77d009ba6e7b69158adff8654134c6597f5e68637c9b300c7f1a",
    "wave79/review/m2/T03.json": "427bc9f02e0a234c6471db4123ec18435cd06f1427c59ae68deacb13b734b13f",
    "wave79/review/m2/T03.time": "608f141cfd53c5ad85d93fca75ce933e69f8c290fb47577e04d1c906215a3a8b",
    "wave79/review/m2/ap_small_primes.json": "dbc372d38900aa73be7d8c849b0bd46c441c9b5a3b7ba68414817bd61fa932f2",
    "wave79/review/m2/differential.json": "2b72672712c6119f013723f9d465be8734eff9b356f9ad11fd8742d61968fdf5",
    "wave79/review/m2/extend_ap_small_primes.py": "5c87b3e21b067e547bab64f2bba6057db7d6cb5f1e0e875a76d392168628939a",
    "wave79/review/m2/independent_differential.py": "65ff657d2c7a17939a7f1912ae65ee31639c6dcc75b30a2100ad2606a0fb08f5",
    "wave79/review/orbits_tail/REVIEW.md": "315387226b8ad41c882c411cbdbac110f80d134b41be7260e2c3fa1201a49059",
    "wave79/review/orbits_tail/SHA256SUMS.txt": "f86280dc35399db55228f16c329250599b7b81e031e6ea1cb365a6a438ae42c8",
    "wave79/review/orbits_tail/ap_peer.json": "0ad42abc1739c1694d45266f5cf780f02a35579bd234bbd9d2ee2cbc2221e913",
    "wave79/review/orbits_tail/check_ap_peer.py": "51cf85383ef5eb8501c6019ae8518c292829c4575d1cf1438e6c132e574652f6",
    "wave79/review/orbits_tail/generate_orbit_inputs.py": "8821348c6ff655e21f8244e7eb26f63ff9db2ee146689b3820978b277556bfc3",
    "wave79/review/orbits_tail/independent_m6.json": "d21565b0b17b4d688c9d51a434bf4cf4a84bbfb707b0d05420077006975a56ec",
    "wave79/review/orbits_tail/independent_m6.py": "cbd7827fc0084d6208512376af07f01b7893f5573983eae4b15c5f87b9c3115d",
    "wave79/review/orbits_tail/independent_orbit.cpp": "e352ad5984cc520851d3aaae5175773ea57bcf3047276b5a7a27de87f5a08135",
    "wave79/review/orbits_tail/independent_orbit.log": "8af45c8d97d6280d1020bbeb22e27d3efbc9cf76a8257098f78be1e293de4ccc",
    "wave79/review/orbits_tail/independent_q13.json": "bcd1cfeae409a0249b3dec47d45abebb65fa42aab0e72d94926dac94354a74ab",
    "wave79/review/orbits_tail/independent_q13.py": "17408fb7633d8431dcb0f31fb056aa89c54199d6c4e648416260185a86c3aac3",
    "wave79/review/orbits_tail/orbit_inputs.txt": "39d55062c95594444ac5c4ccd06f00821f1ee3ee8bd93b33b37709da25208bb5",
    "wave79/review/orbits_tail/orbit_witnesses.log": "aa0eaacef5dc771a391419ddb8db58e6d30e018ce86368d76351ce6cc14b0e76",
    "wave79/review/orbits_tail/t04.json": "99d7a23e9ba2038d6e2909d6c81f557eadcb758724d9de4bf28dafd5a6332371",
    "wave79/review/orbits_tail/t05.json": "f8182f0c14cc7b6ab07e2b0061338d8aee518a1a475fce87a9db8e6d34774d49",
    "wave79/review/orbits_tail/verify_orbit_witnesses.py": "c8ab3bd330d5112949e9c59f1b7f06505093170953edaa844441a4d6a8397f94",
    "wave79/review/q17/COUNCIL_CENTERING.md": "60680e2041555e0420acfe15ac16c27c0d0da622450ebe0864fb3dd12a39e7f7",
    "wave79/review/q17/REVIEW.md": "5880e8e42241149bf8e1dc16fa9dda66b1f65b07fa0a8155b59542c631f03e2c",
    "wave79/review/q17/centering-check.log": "c276be4e08dd42f584b77da0647ba0b41deb1b9e7c9757a2d28fa8e3c364dd13",
    "wave79/review/q17/certificate-verification.log": "32bd20fc966c32b48d1b65599963f5fadb58c0250c600cb565cf3e513b52cc2b",
    "wave79/review/q17/check_centering_recurrence.py": "d017109ec025a3fc14584bc1b974fd6fb4186e6b46adb85a793bc8786c7530d5",
    "wave79/review/q17/exact_relaxation.json": "795ad31005e361ce029e32d91477773ed0949d7536ae8945cf228f7c7c36c715",
    "wave79/review/q17/exact_relaxation.py": "9e9814e84cfffa0ca31ecdefc704fe82fb490194e6ada88578a59be23196b832",
    "wave79/review/q17/extra_c_bound.json": "c37ea5881cd19bc3c29cac332fee18d733897bd49e787254c2463c8d4d00ddcb",
    "wave79/review/q17/extra_c_bound.py": "8287cb4cb724b3029f2ff539e8578e47fd48632a85fd6daf7e5fda1109667058",
    "wave79/review/q17/independent_q17.json": "f38477879f51729f27dee3937146238afa0ab5de573c179b42f20e330b7f88e9",
    "wave79/review/q17/independent_q17.py": "88f9fb2ddf6087c88fc83c5fe9d6c35105cf1b95f52f106d266792d6b3481a51",
    "wave79/review/q17/t02-live.json": "a03ea0c1f6b714d09820502b296d260117e9ae3f9c26d45654cfd3f534e48801",
    "wave79/review/q17/verify_certificates.py": "35addfd52f42f45401052d2c741026c8a59138bc98a7074cbe9005693752b3e5",
    "wave80/review/SHA256SUMS.txt": "4d9c9d23b3ab034eb870aeded2ec97ab5149e008e24b4857ec3ef14a7506effa",
    "wave80/review/VERDICT.md": "e2c7db51de6c420c1a1d66e21373ff2ca1eab64e0dd887cc9247adbaa078d93a",
    "wave80/review/ap/REVIEW.md": "7be2c74fc8e73e426ed34f72f58f1df191a440944492a880a1855f0d04d51e47",
    "wave80/review/ap/independent.json": "9b256ab9d56744519ab99c6bd04b2df3db76ab0a2b6eb3e294889b1d0dd060db",
    "wave80/review/ap/independent.py": "fbe24a0d4b29e9d0c8e987870c8fd21dd5bdcffef76b3ae6372ab1e3dd78e1f2",
    "wave80/review/ap/t04_live.json": "13e574ed3fcfd6f4e49cdbc7c2ef55059062a280ba0856174af875cf5c558986",
    "wave80/review/council/AP_PEER.md": "a400858746ff7846ed1880040ac01eaa9baad4de2bb1fe0102b348592e8f5fbf",
    "wave80/review/council/CERTS.md": "a0a0cc6d70c011d69db1a594dc3034e5b5725d9f29afcfa146f4eaafc7951f4e",
    "wave80/review/council/COUNCIL.md": "6ce1a334e4648dabcf88e7f824b5e97f7182c33c35efd413f9fc4ec3daacadd2",
    "wave80/review/council/FINAL_COUNCIL.md": "966d9da9dfb2672cbf38fb0f19404e8356a2bc4184e64591581543641a272bd7",
    "wave80/review/council/KERNEL_SCOPE.md": "e3298f675d12b1a329424dd4c72f500d7c5920a43299a06363aa9ef68fa98394",
    "wave80/review/council/M6_PEER.md": "3bfbca867159548a6f030abf56146e6bfcc27eb2dd2b05f8cd210df5092d6f0f",
    "wave80/review/council/PROVENANCE.md": "2c6332a85f54e3954c5fa1ac6fc35648f8428ca68cb2aad57d36fb1e39185dc8",
    "wave80/review/council/Q17_PEER.md": "db60a0da7f0ee267aa7c1a7329a89e12be66776b117be2a5229c699a4f7da888",
    "wave80/review/council/RANK_EXTENDED.md": "ccee00f773d137c51e7b4e8e938632877b1b0b36380abc17e6f36e3a37d39856",
    "wave80/review/council/RANK_NEXT.md": "c4179385c0f905c3b99df2b5c4ff845ab6bb046ddeb15a978b37c642d2a0382a",
    "wave80/review/council/RANK_PEER.md": "15711994c6be556f424c241a44f8c0bc89fc774475f5fd638e53483751011728",
    "wave80/review/council/REPLAY.md": "7f7e4d858bb603bc6b297ac152957192f0bfe53ea610b695b6bccad75bfe5be0",
    "wave80/review/council/RESULTANT_NEXT.md": "1cddaebcb02f96e81c2414aceeda96cdd1bd5db0bd434c309cfa2e93ff5ed735",
    "wave80/review/council/SECOND.md": "309d0ef07615697fad7c729b243a8b73a5fc11b6679578315cc8dc6bb9376b94",
    "wave80/review/council/check_m3_certs.py": "1f0e80d3aaa3bf5368474223748eb572f54b89f4e80c16526c6fa7248562ed46",
    "wave80/review/council/kernel_scope.py": "7788e9a92ff4cfd0e45d2b4cb06dcd9f6fabaff1fd444606cb295cc222f15cf5",
    "wave80/review/council/m3_cert_check.jsonl": "919ef8ba206f8ccbb78420564241b33e917d7e7629957e42bcf7eefe45df3ddf",
    "wave80/review/council/m6_peer.py": "4f9cff4a9824fb742644c835b3fb9fc71091ef5c30639f24b931931c14670448",
    "wave80/review/council/rank_extended.json": "2c004e37d74466444e2e4a51806eae0de3f3298e1b4154524bba4f9fc8303012",
    "wave80/review/council/rank_extended.py": "c6eb6dae5fcb1024812c445124ee31fea9328ade67772dc45c74e4a98abb5bea",
    "wave80/review/council/rank_next.json": "b345e1ff6b8d6b3ad972370bc04a4d2143d8553003e41b93f8ef8470a670786b",
    "wave80/review/council/rank_next.py": "4045587d9ac10aaea6dd9eb917227d184649b6ddd3207d3f270b853e0bd1fb54",
    "wave80/review/council/rank_peer.json": "0abf691e665f1c1c42928d9f7055b52a7f7c299d76110854943e8fd0f97d673b",
    "wave80/review/council/rank_peer.py": "c3aad4b16e879c82ad54d4079a8f477d0448ad7badb8f6aa1724969cea828624",
    "wave80/review/council/resultant_next.json": "d0ad49f8c72f5065f4c73e7dfb74d2d7a3d734e5a305f9bfdaa477ef898970e8",
    "wave80/review/council/resultant_next.py": "8d57e2f5607bedcbe99c0c26b2cca54df33ce53c736f735b17e252d63a593005",
    "wave80/review/finite/REVIEW.md": "22e835524b8bc5ce58c7bc0eb1d6acf36505194fde4130d364cea021469aa658",
    "wave80/review/finite/compare_gmp_products.cpp": "51966e5a957fd3bc2aa5020b3ce16816c3950418f13d8f4b73096828ca2e8306",
    "wave80/review/finite/council-m6.json": "63229ef8fc5263eeb34a7ef304d5f9e72ef4d7a67220f40f3645a8c923707793",
    "wave80/review/finite/council_m6.py": "96ad95b9437da11becfd9cca51faa40c13cbc3855509c7fd3e02abc75ce05fae",
    "wave80/review/finite/gmp-product-equality.tsv": "6bea81dc00152fea7fc119cccbe8ac7a4dc0a8d6c9efc37e1f852d3c73ea4fd8",
    "wave80/review/finite/independent-primes.json": "6b5fd976749bdc7e899df8ddb0f51077778a0c9bab0591d3e864568e797c3b8e",
    "wave80/review/finite/independent_prime_check.py": "db7de0e1628ac7d6a6f0de1e9d1205e13c139b5efb7cbf73976fda3d48ec9e62",
    "wave80/review/finite/t07.json": "59a4e2b2a76bd4a51b2e797a34647a6dbaf844d6f7d707b8ff2ce810f9d2b749",
    "wave80/review/finite/t09.json": "d3113c9cba61b9a5f2bf1eaa4083a738e7253b73c265f72258f5769baf470b83",
    "wave80/review/gate/COUNCIL.md": "e39b83baf0dad510b7ff0509c446992e57ef656cdf58cd2efd6e6151371149f8",
    "wave80/review/gate/full_dispatch.json": "96a35253f0ee49ddf51e7036f75e0a4aff2d11055d4fb439d017ce2bdce8877c",
    "wave80/review/gate/full_dispatch_both_flags.json": "2f6bb1650f1251f514448d8d53cffee08e578199d92a8aa86cbcae46f7fd5b17",
    "wave80/review/gate/preflight_negative.json": "0124b9d7ce41a77c313cba6542b6e2c9ce10869d914f09ebb6831a9bebba912b",
    "wave80/review/gate/report_consistency.json": "aed845bde234819195c7df83c63c97da2879c32bbe394e11b5b44e2313cb7ea1",
    "wave80/review/gate/report_consistency.py": "724e0fe7d79fda3277117934c09a9358b55810c03248a7d5897717bb40488659",
    "wave80/review/h3/REVIEW.md": "8207f1a97543a481988654d49b67f8ef5277b9e7d3d4f6e3af55c5d9f6cf415c",
    "wave80/review/h3/independent_cubic.json": "3369b8fd86cd68911e8581747406f94d391a99fd7d681884b6545e1d7303f9c2",
    "wave80/review/h3/independent_cubic.py": "7aa7a71077d7303c0fadb8a853695360cfe48b58ca9979d0dc4be339917c3510",
    "wave80/review/h3/independent_symbolic.py": "864ab592a7fc969acb3a03d33c731ea9e5dc148eca5bfca507e157d9e6ea7716",
    "wave80/review/h3/independent_symbolic.txt": "d8810a5b0afe0b8e4007647df5446962669bb5f55621bef019eeb23d808f4aac",
    "wave80/review/h3/peer_reciprocal.py": "885f81f23db7deb8dd506b57a8d6a25d10d48ffb89a94cdf5b06387f02d6af10",
    "wave80/review/h3/t01_actual.json": "edf90396cf0fdccc9732bea85f305c917603b1ff7eb11227c7840beb6bffeb7e",
    "wave80/review/h3/t02_actual.json": "97ea9fc56a165efdbfb9f49aee95ba32a6a93a5bd79eaefb6704e3b2e798a27a",
    "wave80/review/m3/REVIEW.md": "03dc65a24a1b7e526e9b4cbf2826e6400dd8c0753c38859efb4a384c523f31e8",
    "wave80/review/m3/certify_factor_products.py": "1a3ca58a278d33d2a15f4f8074d210d5e0951f814087736fbf83becd60239086",
    "wave80/review/m3/factor_audit.py": "2e2d0de4df0703d1e26b1d1134988f025bf3c4dc010356fa794e654da441d115",
    "wave80/review/m3/factor_audit_live.json": "563cdcf957fa319e573e206ed86ad292873298388d5ff6c8d47ef6a24b1bd8ce",
    "wave80/review/m3/factor_certificates.json": "acd534c6a62611e5ea8dd1fc1b5bb6b295e0ded2ddb888a34ed3bd9225dd4046",
    "wave80/review/m3/factor_products.json": "9bfe30fd2bef3fbf4d1c6f22dc0481702660a39094a1fee33b6544ec63d3e399",
    "wave80/review/m3/live_t03.json": "510dbb087d3be727b37910eed03283dbf41af10d32a68497455c1bb45662af12",
    "wave80/review/m3/reciprocal_recheck.json": "9499cc23a735377553bbe06eb1a332f3941ef94fa2abb768ef73e2189176d75d",
    "wave80/review/m3/reciprocal_recheck.py": "29e1cff91af8bb36a0f3ef09a1a7bbc31e62f5780015fca5bd0214e09eaaee21",
    "wave80/review/m6/REVIEW.md": "3a6845fa2168dbbefea7c32779508a295520772110288d4c65ba704242dcb4c0",
    "wave80/review/m6/SHA256SUMS.txt": "d188cae887fa8d029257cb7741fbc22a9f5753c58869e6fc7272773da480817f",
    "wave80/review/m6/independent.json": "01b088ffffb53e4a39e68c0c47a406d83ac0b16fdd4bb050dd38ebffabd5e040",
    "wave80/review/m6/independent_m6.py": "bc302d397ff26d3f7e78090b25f06e2731e1c538f161d0703797425fa1a962c4",
    "wave80/review/m6/live.json": "eb1058676d6df9e74b398324dc2b4ae756d11f1ee060231bdbc450a0642a22c7",
    "wave80/review/q17/REVIEW.md": "3b0828fedf28a6bbe17596539a6843215819c3158816ff7ef4d0a1f5e2614f95",
    "wave80/review/q17/check_independent.py": "1e4780a381e70b5d372ee6145dc9c1342648db6eb97eef2b86eae7f322dab322",
    "wave80/review/q17/explore_cuts.jsonl": "37ec43cb029d6db5a0b84ab051430de5786ca0d2e093670f6c5e92fe19f389be",
    "wave80/review/q17/explore_cuts.py": "9811c44032fa65540b6209fff045d7ebffbd5732b2aa18fa8276ed62608785d1",
    "wave80/review/q17/independent_witness.json": "775b98280d2c57bedc6ee01e1daaefcad8328dcfa2522a55d8bc7c63981e851b",
    "wave80/review/q17/live_t05.json": "2547722dbbca661576a6c40049d091b3ba357e77ded89d8c271e529dda4e366f",
    "wave81/review/SHA256SUMS.txt": "ca9be37830350015866d98ca9d5dabcf11d99e92b38dca8a28c717e1fbf9d001",
    "wave81/review/VERDICT.md": "2c1010d081f706e9c2e0115fe7a6524a9a6e69a211a573f5cd1a54259bedfb59",
    "wave81/review/ap/REVIEW.md": "ed2ec0a57f40cdeeba39586d6c9777db0786e7a1130811ef695f4743eaae227f",
    "wave81/review/ap/bridge_construct.json": "68bd07810eecc571a634e6eb34d62e6ee1cee52cbfe4eb7aef82c0e707636e19",
    "wave81/review/ap/bridge_construct.py": "078711337e4dfe9036ec14d2c2cc6a3bad4a7c64e2abde7e65d31fd71c7ebe81",
    "wave81/review/ap/q17_independent.json": "6af4feeea08c7db580ca26ce287145a4dea2f4712d40113a5df9f70d2458dfc4",
    "wave81/review/ap/q17_independent.py": "4f74b2a7d1c4293fd25dbd1c53de33afe32468b0a9e1c0f7af3fe7182cd3ac29",
    "wave81/review/ap/t05_live.json": "5daae597e31591e5b02fc47b514660723a7339f7d48ab1eed23a5d80a397bcd1",
    "wave81/review/ap/two_residue_extension.jsonl": "15f8266182d3c9e25c913815fc28e3c2244974a10edad8c005d1ff9ac3abb7f0",
    "wave81/review/ap/two_residue_extension.py": "f25f28d50fc4eb236de65bc78fa9bad6541078db44289fd9407c31db38735cd5",
    "wave81/review/council/AP_PEER.md": "a878adabe233dbd49f78d66f00d3aad373d1483532a3bebaa4b5735b4bbb1a80",
    "wave81/review/council/BRIDGE_SCOPE.md": "299c6b88296075419141844a48856e44eb800c83ec2af3ddbe08efd8581cfcd0",
    "wave81/review/council/COVER_BRIDGE.md": "308a73f739eb30c7fe5ca43f18c49d3c4ef80ca0770dbe94c236ab3e93b05ddc",
    "wave81/review/council/COVER_PEER.md": "49512871048b78af320c4516f1e51066e89eda6f9974cca85bc7a781b8c40a6b",
    "wave81/review/council/EXCEPTION_PLAN.md": "4d2e776cb1966abc4ef2c55d94a5feb00c59ee49129da784b1edbc884c0c5fb2",
    "wave81/review/council/FINAL_COUNCIL.md": "1a13a23e5e82a219feea715a96d9257bda8e2a0f71b2e8c761c6d70b4fec5789",
    "wave81/review/council/GATE_PLAN.md": "7c94e95ced872111490c4faef07abe36626fc9d7d0081c964cb45064e907cd93",
    "wave81/review/council/GE100_PEER.md": "f46202b144f71e32fc2908fa22cada887dc81997ce21a0cd6bdd1ac78cdef50b",
    "wave81/review/council/INTEGER_COVER.md": "4afbb4f6b8f8cc104a6584a43cabde8a6d16569937ad0308878a3b7a5ed05452",
    "wave81/review/council/M3_PEER.md": "0bab38965d3aa841df7a02fceb99f3554fb590c2a4e63a0bccb672258e4b4353",
    "wave81/review/council/M6_PEER.md": "3705955644075226453c6a6f0c0b9beffd6645779bdf183bde17e2b68ac25a6c",
    "wave81/review/council/PROVENANCE.md": "b82a0ada878955dd2649c40f82bb3ae952a0d2d2b1579a689f2f2ea37e5d7a40",
    "wave81/review/council/REPLAY.md": "4698b834a8b2fa7786d1b7af3c7babc877097a129df055c5332914c99ad94bb5",
    "wave81/review/council/W4_PEER.md": "15d52d6dea15ed97c4ff9bd905b7a14e6816a16414fad61f1122f92cc99d2bd9",
    "wave81/review/council/W56_PEER.md": "1b4deede1c3b6280c12a5e533a966a20fa764344e4f4c252114bc42730ee5309",
    "wave81/review/council/W82_PRIORITIES.md": "71fda181bfb0921c58032481f53c8d70e14badeb2fd7d6629d1da546bfcc157c",
    "wave81/review/council/ap_peer.json": "0b6bb501ff73dbcd5648b3e151164b95f67629ff71260b6cab40bb3cbb5c1319",
    "wave81/review/council/ap_peer.py": "8cce542ddfdf7e630e29d14665f68b0781cd9e25f9727a7d4013b0092578307d",
    "wave81/review/council/cover_bridge.json": "99ec5e9e2b713d59869cbf84a7e5f917ffaa973e7937f925398fd483e592c892",
    "wave81/review/council/cover_bridge.py": "2c38365696a9486161ab67aa03bd18998b4493ebef9073173c13e5c563da7ed3",
    "wave81/review/council/cover_integer.json": "a380fe7d1d975115ff38b5276881f92618879b9b7d43b4aed2e37a4b69695118",
    "wave81/review/council/cover_integer.py": "483affdb6a9d24f833503bccba309ee4526d793c7d5f47f05e3432d82bedd5e4",
    "wave81/review/council/cover_peer.json": "9843ed371956761b90dbe6047bcc4f801f0d9cca58764ed6f6bcbdba4f9b7524",
    "wave81/review/council/cover_peer.py": "74a613b7146ef0af8bfaa789c4ff9f2f9a3a812fb45dfb4fac2229844733190e",
    "wave81/review/council/ge100_peer.json": "fee6dbb00482bf05bf004a8c136f7d0428792d7227033c36a7e6bf500152978d",
    "wave81/review/council/ge100_peer.py": "5a2a5839347094943129351185e2610f85558eaef679ac33f1b0dbdacb306a9c",
    "wave81/review/council/ge100_triage.json": "f4034a618c8b257af50f54369332be86a6d96b8070072cfd1ee6b295e8754ebd",
    "wave81/review/council/ge100_triage.py": "bd3efcc6b70c00ad98c8b8373f8de7b23770504e3242c6aed67570e4fa9259c4",
    "wave81/review/council/m3_peer_replay.jsonl": "62eede374d8fb22221928a76771572bd8b02e8adc0cd2f446b409268eab6a709",
    "wave81/review/council/m6_width128_peer.json": "0a1531d2b8a2c14652cd8189e186f0beadc06c0f9a817c06cf3876ffae8c9618",
    "wave81/review/council/m6_width128_peer.py": "ec6804436e910874899195d1a0a3585c0f9290cedfbadaed45152e7ec54caa20",
    "wave81/review/council/specialization_roots.json": "1d7e7228ef42d421e6366098fc858fcec72d1a2382a38613847a83b162465551",
    "wave81/review/council/specialization_roots.py": "f323498f4908efcce833a5597791e5208f9e2ee8dc4576e61f8976548175aa57",
    "wave81/review/council/specialization_trace.json": "e757d85f2b9528abdb85ee1e6232834225b77d4c3b691e321d23bac82a98b327",
    "wave81/review/council/specialization_trace.py": "ab66628eb53a3e6ba1eb2761b27820ceb794ca5d2de156bc07ea46eb9da834e4",
    "wave81/review/council/w4_peer.json": "d277882b5a4861e8f70c9ba6d4938e79538ce7915ab7182ef6ddc577b7b8270b",
    "wave81/review/council/w4_peer.py": "50b1d99e611a0fdf365b09b132eeaf07337180e7441fbb6beac1982ee46b2b56",
    "wave81/review/council/w56_char0_squarefree.json": "dc4d2b2cfc85f936606d8f64a7e37db0d2b944dbced7379385092a5465957bf9",
    "wave81/review/council/w56_char0_squarefree.py": "d2f71bb46c40fbd43f000bc0a3e07e41b5e6ccecc513965a2440640f95aafc80",
    "wave81/review/council/w56_char0_w11.json": "dba0d553769c54934c7a984749507add8c3111e1055064cc8233c43cd5637d76",
    "wave81/review/council/w56_char0_w11.py": "e05d99103eb5f5ebc74cfb95cdccfecf4b651721cdd526c4388ce0c0908073cb",
    "wave81/review/council/w56_char0_w20.json": "76318656dd4c8289c595378e191f93e51ec91b1284309058790d9bf1fa237a22",
    "wave81/review/council/w56_char0_w20.py": "2ad08f0b052dccc0da63190c90d7d6fca1add6f51ba986ddafe147b30755d67c",
    "wave81/review/council/w56_finite_peer.json": "309c3dff47a1230328f31c117e32350ac8e2237632761f947a785102d1eeb9f9",
    "wave81/review/council/w56_finite_peer.py": "0cb22354579ae19df7e74fa0c1172cf7ae97061f547726a2917a0652d507882a",
    "wave81/review/council/w56_local_cover.log": "3ccc3428f19232172bfc1de43e04759bc3c5dc0fd6a842ea9fa6eab87dee4a02",
    "wave81/review/council/w56_local_cover.py": "a599ae512441cc3b507f1c54be57acba66693ce2e7f6d8a7465883e1bd441255",
    "wave81/review/finite/REVIEW.md": "76892b761fddc5dd066e431d30adc35edaf7281ccbf788e309230cfabbbca1d3",
    "wave81/review/finite/SHA256SUMS.txt": "dc524173bac912d180cf2002f7ad7bfbf113579c09d0bc6fbdc776579cf8fef7",
    "wave81/review/finite/independent-primes.json": "6b5fd976749bdc7e899df8ddb0f51077778a0c9bab0591d3e864568e797c3b8e",
    "wave81/review/finite/independent_s19.json": "82c1fcec0cec9809392ead2afa25078c0c097d274b53d8c7e7d7c38503ea8649",
    "wave81/review/finite/independent_s19.py": "18ec1f4d48d4d5cea8b6ca928f1f22da746f418a6597ec56831453ac3cdf52f1",
    "wave81/review/finite/m6_peer.json": "6922b1f63c624102a9d178c0bdbaa32660ea19ba2e5cc6a749be7f9cf35c21e1",
    "wave81/review/finite/m6_peer.py": "d5f7e41ee9fd6b1d3954d7d74a748cca58d194c7025936b4cf6b5157d28fe38f",
    "wave81/review/finite/sample_gmp.cpp": "781e98f5bfb7e77dda8acf6d6f48338fe2ee9c73ad33ee623e5ab47045256e12",
    "wave81/review/finite/sample_gmp.tsv": "3387e761cdc232d61f0f01e291450bb6ebd317b48aecced9d9bbf989cafc2425",
    "wave81/review/finite/t07.json": "5a225f7bfc37cd1cb54fe1a3159d5a533a1e4b4f4905a86b0ade144b54a054ed",
    "wave81/review/finite/t09.json": "0bf56edac5bb5c87063aaaafffbeec6f7ad64411717f4e68eef4b5bb17a7c66d",
    "wave81/review/gate/REVIEW.md": "1348e437704b70fcf913efcc280a0490409687b0933a8ed40c35f058f55b6658",
    "wave81/review/gate/full_dispatch.json": "bbfa0866a62d5959e238abb9935d53b5dc5d9e6cb231c9a55aa231f629c06e30",
    "wave81/review/gate/report_consistency.json": "6e16d655cec4b8e05e314effead7c55e65e5453f028bc9acd64ce8fa04db9640",
    "wave81/review/gate/report_consistency.py": "e9055e747d5f059f729b8df13d03d74f84a13c61a8a6c57128801aee35f57eb9",
    "wave81/review/gate/t08_live.json": "1f23e6dd269aff9f729e484a45541cbdf3cc45e507eb629d1499b83ac79a209a",
    "wave81/review/m3m2/REVIEW.md": "b6d0a7387f810f89b95ea9fb3c79c04fa025c2a4a2ed40ce8fbfce22df70564d",
    "wave81/review/m3m2/direct_rank.json": "32f67ce5936af7ee1e2dd672aa1bb6b6192c37e9c008341293d7b3c1fa8ac57a",
    "wave81/review/m3m2/direct_rank.py": "d53c544cf9ee12ae32f260656dfd15c8d7d519c5652dc799c220ef7ffa8a3016",
    "wave81/review/m3m2/finite_cover_examples.json": "a9f222ec2dc4453f0e3842d693b8d1590df36764cb54e111d8e79c99d2ed3cb4",
    "wave81/review/m3m2/finite_cover_examples.py": "95bac55e5c8b8c0008f6241a337ef4cac5172ea54dd18513a8fe18dabbeb4b14",
    "wave81/review/m3m2/independent_t03.jsonl": "32b88398124dd281eae420e5014b21efc7f941a3802c51ae4aafa10af4403e70",
    "wave81/review/m3m2/independent_t03.py": "99c34dca7fedec07a27de4df541c4a0e9138793c48b6bc15db1c3383c22d18ee",
    "wave81/review/m3m2/independent_t04.json": "3369b8fd86cd68911e8581747406f94d391a99fd7d681884b6545e1d7303f9c2",
    "wave81/review/m3m2/independent_t04.py": "ec4f9b2ad1cf87a17f4f13dd706fd7fce4db3ad8467653e9acf945be2129658c",
    "wave81/review/m3m2/integer_cover.json": "37c8ae70ff8495f8584aa2e719f06d049ab33b87e7f096fbb87c03380398e7e7",
    "wave81/review/m3m2/integer_cover.py": "5f0fe40f4b5f7baaba62bd7c899bf3a5f1c17845f4b1b8ae77157d04d32bb6fd",
    "wave81/review/m3m2/t03.json": "3ade2d61d26070c55564df7ef247d323e4e6761e70159023377f441d4ef91590",
    "wave81/review/m3m2/t04.json": "2538bff03017a94a3da99ee8e8dd09fb57e6cd991cf0180cefc0dade78105987",
    "wave81/review/m3m2/verify_char0_cover.json": "1e9373f8e94a733291796cf1d7e30fd09e0622cac30572a9748bc13f140c8127",
    "wave81/review/m3m2/verify_char0_cover.py": "af9bd3b2efa6a897fa933c26f5b7351a796be0a45b01acf0412ca1897ad23df1",
    "wave81/review/m3m2/w11_extension.json": "68cb3141457bfe130977e0ac00090ca6adb2aa4ca0f39d117699c550468233bb",
    "wave81/review/m3m2/w11_extension.py": "641d3694b114a5203ba1b84dc3d019f9b9ffe3726fe608ba5b2e62b7cd14c97a",
    "wave81/review/m3m2/w17_extension.json": "ad372060a7787893dc6d6068e7987e5a1c4de288822f405f20aa807a5208b617",
    "wave81/review/m3m2/w17_extension.py": "e220ef073b0cf69ba67212f4d746cdba346e235b313f188c60bbef20adcb99f3",
    "wave81/review/m6/REVIEW.md": "286b1d439d7a0f2e1f245316b4a4551972cccb9df605a933ff957b095f6d4acc",
    "wave81/review/m6/SHA256SUMS.txt": "a0924567c3925998aa3b4e009fe0c92dd767ae6ee762eded6c7a6328a418617b",
    "wave81/review/m6/independent.json": "cf62d8e84d9930e160a7fd0eace7818110733e2884342cdca75b14884dd62c12",
    "wave81/review/m6/independent_ceiling.py": "489e4689776b07d4539fbaa658f050e46fe5a5786b1db7a51256e4fbb770a45f",
    "wave81/review/m6/live_t06.json": "1d3aa927b286a4d6eb4b128348ac2df4e58a1acff97a8526354a9318a745b4ec",
    "wave81/review/w4/REVIEW.md": "14afb2f112ebe658f8cba1c4d7e49e6a71e1bc6975bc1ff1038c32db02a88088",
    "wave81/review/w4/check_specialization.py": "7e788834d16760da46ff101250d017fd7a1e71e6b39d9e81e8e7f24842e1d413",
    "wave81/review/w4/export_t01_ledger.py": "6b0b5a98d00d74fd0022cb2231fc349524e5e685849da9bd8ded3a52da052032",
    "wave81/review/w4/ledger_crosscheck.json": "705dbf170a08cea0b99eff76990f0f4f095abf8e7b5c0d8e8d39c26bf79e1eef",
    "wave81/review/w4/specialization.json": "263d1689fefd6ce1beaa1c26009c641f613f40c35b56b5dc82bd0db94d1cc356",
    "wave81/review/w4/t01_ledger.json": "c1b1bd71c3fee056e4f6533fcb6169fd268a131859af4536ba5b844b2241c2e9",
    "wave81/review/w4/t01_live.json": "730ae1c955fda92ec0d4ec9a2c07bb2bb78aed46b14f4f5d886449a21c639430",
    "wave81/review/w56/REVIEW.md": "33f1a3f9aebe0c36a1f9ec8556290718c219dbcc3848cdd2f259a9bf7bd06b03",
    "wave81/review/w56/char0_extend.json": "2b712860f2c0c0734f9b4d34279bab5f76963449b462d976fb691943de7a9e8b",
    "wave81/review/w56/char0_extend.py": "623c5bfe42567a21a5263cee5ee57cb274514adebf99da0e7dc2a0839358eac9",
    "wave81/review/w56/exception_attack.json": "7de8ed747268ac41e140de35c6132f5b614a8dfa4de0bffbffc4d097ab754ac4",
    "wave81/review/w56/exception_attack.py": "5c94585951b85ccf0c7446eed1ae85273f80b47ba909db303d2519770e4bded7",
    "wave81/review/w56/independent.json": "58a22d24716712f08548c8af21bba922731ec7d47169b3b188d2ad15286158d9",
    "wave81/review/w56/independent.py": "db35617d2d2a8a9bc6aabaa1a486c94ae108dcfa26b210b7007568cc42488a7e",
    "wave81/review/w56/live.json": "d37e52eb8f9875a7acc3f7417bffdb7589b23873e521c524ea1592c2db320fbc",
    "wave81/source/SHA256SUMS.txt": "c2a4b897870c6ada5000797070a578a237c48cfa4b33395e9115c9139e8364fe",
    "wave81/source/W81_SYNTHESIS_AND_PROOFS.md": "cbdfa153e41d20e10d7488bba9a8be16ff6ed745a5d79a666e9fb403119b900f",
    "wave81/source/WAVES_48_TO_81_DELTA_LEDGER.json": "74d9ffcdaf7eae65ce3ac0fe1909588f23d7379a66376d8de3818e6f69f694fb",
    "wave81/source/external_preflight_w81.py": "35006b9e0718806f696f82fd1e01c0b84455b5d09a2183af51620497994607a5",
    "wave81/source/run_w81_unified_gate.py": "23b4297a701ab68b2e2f4e3fbeedd40dd8bff8ca93fb2ccb5055dd402ae07a97",
    "wave81/source/w81_gate_validator.py": "dbfff053d10789bd2c0fbe181190d3beb21dd3555c0daf9baf0c65d49a90320a",
    "wave81/source/w81_t01_w4_56strata_exact_resultant_closure.py": "598936c8c2d5f5fe81f2e0a4f7adf9113c5dbf514062ba18fe02a2da5a7e9ab7",
    "wave81/source/w81_t02_w4_7strata_and_w5w6_attack.py": "29e9cb054f5145aa30bffab1bfa1e1c43314001f1f69e8a6473ef74e897c740d",
    "wave81/source/w81_t03_patched_v2zero_v3nonzero_closure.py": "738cc8e12e07cbfac650539c6e771273c9f5ee70ad20eac75711dc82051dd9ca",
    "wave81/source/w81_t04_m2_cubic_77bit_and_kernel_scope.py": "94fb6bc1d934eb1038fc13f5de866986ba5af7fc55f2a8def92cfbdbdbaf3e4c",
    "wave81/source/w81_t05_ap_2040_and_q17_audit.py": "29747cdeb207397bd229719b26f7357d94389ae155336b8ef4499f43e17e3ddc",
    "wave81/source/w81_t06_m6_w64_1412_and_audit.py": "3325181ae1204673d5c1c08831b0ea58f2d8c2b2277460cfcafc2db53e10d15c",
    "wave81/source/w81_t07_s19_exact_and_provenance.py": "450efc21894a05c7193d5e18a06c73315a7645ab888384b8a92b0ee508f62e90",
    "wave81/source/w81_t08_gate_selftest.py": "7a371f21a64f6da6464fb6427da56965cd2d1f1275abe8d749e6505f39c924f9",
    "wave81/source/w81_t09_scope_certs_and_w80_manifest.py": "84cbb61fdbc87dbed7428d091126f725f86ae9d1c52084ab8697feeae75f7a95",
    "wave82/review/REPLAY.md": "43a7628c35011a6059665a4ef7fe93eaeb96df513ff516b04e5fd8724b30fd3d",
    "wave82/review/SHA256SUMS.txt": "a1d810da32986e0cc7d49264d346f8a0078cbcce565d190b2af18b50567933f0",
    "wave82/review/VERDICT.md": "d0f96554ecbd05fcc38777dc6d3ae278b3f0b10cbd905b6041ca3c6530d91219",
    "wave82/review/ap/REVIEW.md": "71c50614f8f15ba61375b7779df50cc0a55d04c94dab9d5f564f8c157a633a2b",
    "wave82/review/ap/independent_symbolic.json": "c5e4c10a964af76e32360d60f6cf34dd6cbe0ae46a21d1b1d2ceaf6b200ec61b",
    "wave82/review/ap/independent_symbolic.log": "40ccc4e5576c8e0269ed69b6984c3cfdba951069712723ff8697dfc653552bb0",
    "wave82/review/ap/independent_symbolic.py": "82177045d165f06203d4ad6ff8552864e5b41f11e7e0eac5e1da15b492937522",
    "wave82/review/canonical/REVIEW.md": "5671632eb051c3ef8342a8642e598241137a96f3ed2710177bc0d1379c638223",
    "wave82/review/canonical/t06_live.json": "8514ceeaa4e6ca3949fa02f6a49db283cce1f59e01ff3823671b890265f0e2f7",
    "wave82/review/capacity/REVIEW.md": "efde936b9a61b7f7317bc09253e0ae06600b7c1745f89a8432a15844582af81a",
    "wave82/review/capacity/independent_m6.json": "10fc4dd38bcf444b7e0ee51d5cb934448713c1a68f79640f285b37738d9614a0",
    "wave82/review/capacity/independent_m6.py": "f632198d2a37ccff1c149cb655e273c2b1d404197c43ed34aeb379a2ddc693df",
    "wave82/review/capacity/t04_replay.json": "673a755f1e981b814714a28abc7b870ccaab87b35cebf3f511b3cf8f200e51c2",
    "wave82/review/capacity/w128_combined.json": "70af3c713dca7df60516333fc7544dc48608fad0a51ba5685d5d7beec174f732",
    "wave82/review/council/AP_PEER.md": "a3ed50faccc3f3f5d73bd1cd6ed7709f0e44371da7b6d2e72e834e78731ec47a",
    "wave82/review/council/CAPACITY_PEER.md": "05d8b9441718147d9f4b7393c84cda63214cf27fa65392fb2d56de83bf81a276",
    "wave82/review/council/COVER_PEER.md": "80bb75e4fd0a8fea6398ef76591fefc31ecca6e0ff68d6f4947cfa9d73681416",
    "wave82/review/council/GATE_PEER.md": "5271709e8113499b4024e150b274b53c78729ef13987e68668475ef07d556bcd",
    "wave82/review/council/GE100_PEER.md": "f179f6b9c4bbda1d0e3d98e280cdfb749c90a371f39993f4315041e0b6b6ccd0",
    "wave82/review/council/INTEGRITY.md": "5cbe3a95e7ba925941f84ce3e39d0dbf3893af2d3e8bde94690b5c82e21e671e",
    "wave82/review/council/ISSUE3.md": "74f047ddcf5cad4e68b2a654d5f5a78218198e05f3f622e3b4bedc48cc857d09",
    "wave82/review/council/ISSUE4.md": "2b535a0629083b94750907050a7e50b179ecd06c02ac80e7b4c2ec20922ef6fe",
    "wave82/review/council/NEXT_PRIORITIES.md": "a172724e194b76418c8d1f9d0b1b325f55fec0cfc346656712d21b9984b4caf1",
    "wave82/review/council/RANK2_PEER.md": "84e6cbca8d50eba32c8be2e0ba5fd4cac6fd352359e78c51f0c33ea84c6b143a",
    "wave82/review/council/ap_peer.json": "3b5f9f8719e20b3101c46149871360eecb2b494a2c6aee127f55745e189de4a0",
    "wave82/review/council/ap_peer.py": "d90bb5596ee078c6e7f792fefe5826eb656375764b0ead1a29339ac7277f9e50",
    "wave82/review/council/capacity_peer.json": "32aaf392cdfad3a637bb488ca23fc1cf9a6f5abcb0791c247c6e5ebd6f6152a3",
    "wave82/review/council/capacity_peer.py": "f91ff5c7bbb0cfe3fdac6d74acd731c5a8f6da1c5cddcde09233a497f71a9b96",
    "wave82/review/council/cover_peer.json": "5aa207c9be5275f2370759d83cf790ef45bfb5472e8c082b4030d8a2cd3b9a5e",
    "wave82/review/council/cover_peer.py": "b46c3eec393d7bae999a566806319997c53d37ce58d41041095606aaebb733d8",
    "wave82/review/council/gate_peer.json": "feeb38dcae6bb3f69cc39af13af956a2e30e137e85b48ae573a3e6e18b6b8722",
    "wave82/review/council/gate_peer.py": "807ad4516df07fc104a667193ff368f2d82882908745d60d12b7b6d1e09756f0",
    "wave82/review/council/ge100_peer.json": "2bee064a3b588a2c66f76acd97be00ce80b64a80c364112571f653f45806a17f",
    "wave82/review/council/ge100_peer.py": "2354122a1b0bc4384edf10e145dc29a5c341ca6a1a61729ca04cfdde0ef5f5c8",
    "wave82/review/council/ge100_peer_gcd.c": "c6b5326924a7813930a4c729e187a5f178b4c192239b6efbc77368c745425237",
    "wave82/review/council/ge100_peer_gcd.txt": "f6ddb786a5791d731c9f077d4978a78e5286006622af4f701cb03f201808d840",
    "wave82/review/council/independent_integrity.json": "b657a3024a0a0c93d403b48b34f326a4281a47de4c65b38e869da719a9754bcd",
    "wave82/review/council/independent_integrity.py": "ced2b35e5bc8bb8b421f5a18a1fb8adefbe63030a7bbf055c8b7cd257b293810",
    "wave82/review/council/rank2_peer.json": "a6149715994928ce74daa3fab34041545b4b1dad74df6f651b2b45ba3d2a3d2e",
    "wave82/review/council/rank2_peer.py": "4b7836c2e6a5ecd0d0c7c0abdf546400e883727f4c7dfca625fb1031e744e47a",
    "wave82/review/council/t09_fresh.json": "ca9dd62b10a069d8892c6ff4c921b187787b851081b3976fe2a3e8208c17b3b9",
    "wave82/review/cover/AUDIT.md": "83c5c5d9b472d8b55637250896a85275891b3a0c05dc9e79fab1cbcb7ab964dc",
    "wave82/review/cover/independent_lifts.json": "a8fe1bada4c1e33f8ee9fb5ea2845d566d864f23963cedc0466167e4d9c610b5",
    "wave82/review/cover/independent_lifts.py": "2e892b7384297eb85321254a4edd94f9c671b3989cf461a7579379649040156b",
    "wave82/review/cover/t02_original.json": "8b1103d2f8e991ffb79063a3e261d5d139fd90ceec831db655041ec59cf3a15f",
    "wave82/review/gate/GATE_REVIEW.md": "8c68d94368693789b5ffe827a9ce8c15feae5b26309d666f0f24c0d0a932cf22",
    "wave82/review/gate/detail_reconciliation.json": "7e0586145069a6c39d9e76628f13ba0ca840c6a2087e9cee8434f3014375eafe",
    "wave82/review/gate/reconcile_details.py": "341b472b85383e403738b66776a0188d9499606ea4894015d8b29c4f115cf03f",
    "wave82/review/gate/t08_live.json": "71f4944e083ce5c26f762a627698bbeab8eb630d6adf3d6bc3e024a46e19d669",
    "wave82/review/overlap/REVIEW.md": "284ca79ec1f86cb50ff757922af4d3510cbb3ac756f0ac3bcf77df61e41a7720",
    "wave82/review/overlap/direct_full_gcd.cpp": "0af8cf1cd6fc2ee3fce6988759aad26ab7e3960be67962645392e689cc4099e0",
    "wave82/review/overlap/gcd_10057320.txt": "7265fe823f7b4ae0422f2bad31da08624d9ce339ec2196d3f75e9a318bdd64e0",
    "wave82/review/overlap/gcd_10515600.txt": "6631bbfe2fdf12334ef31767630e12896f8bac76200b2e36dbf82acc56e6ce64",
    "wave82/review/overlap/gcd_10932480.txt": "13cbcbd43a6965d9216593315ae58537e47508442038783b6fde16212195fd14",
    "wave82/review/overlap/residual_pilot.json": "6f76bfcf330ca5544ebad1d212627c29d54fde4886ad4b8d3d23b694395548f2",
    "wave82/review/overlap/residual_pilot.py": "4b9733240b42ce7a1c002dd87089b40d8df01963f643f0bb9535f064f405f36f",
    "wave82/review/overlap/t03_replay.json": "ca61ff657d098f0a34a88da2a8c6662b1d464d1a2e0a678a3eb56e1942196914",
    "wave82/review/preflight.json": "6b82170a5e6e72693895d52de9719c052cb5365d37edea8e2c81bcb3842bf152",
    "wave82/review/provenance/REVIEW.md": "68a81a81661e5153474a91295512412250b62e6bbe45fd257fb6f568d7b1bcc0",
    "wave82/review/provenance/reconcile_public.json": "6cd599cfebe844c3a0fbb751d17c3fa38e4d013e0d7980836295a1cb32870762",
    "wave82/review/provenance/reconcile_public.py": "cad578a40c036da14cb9f5b68783f7e19c582bfb10430a10e29f2befa3430726",
    "wave82/review/provenance/t07_live.json": "75869ba0c8a163d829b468ceeabd093ee3b065404383108c2c0c024488b6a4d5",
    "wave82/review/roots/AUDIT.md": "11414ae1b6a684deff10d7cb11fe20a04d464e5c9a967c14b88015d22865100f",
    "wave82/review/roots/direct_cover_verification.json": "b117ae9443a5d684783ae4625c79b1f2d0f71d7194a5782a7bd83082e2e874df",
    "wave82/review/roots/independent.json": "73e872d09a71285e9a4a0d4218f80a6c7ab8e75b636ed870af5b083a57055b6c",
    "wave82/review/roots/independent.log": "8da7958adf77e5789c63cf995f03f79aad8a861502eb88987c5af6bda08a89ce",
    "wave82/review/roots/independent.py": "f32858e06988986fbc477a5863b318b48326acb517b9b75fd4d9d36fb2a1098a",
    "wave82/review/roots/rank2_search.json": "187c53fe51bddb527385af7b09e72081793bc0868c4666c28196374b0066ce68",
    "wave82/review/roots/rank2_search.log": "187c53fe51bddb527385af7b09e72081793bc0868c4666c28196374b0066ce68",
    "wave82/review/roots/rank2_search.py": "5dfc9a6bf031f2ad8c1d16f1d648c74ce47ea5de993aff989fdff3b6838eff98",
    "wave82/review/roots/t01_replay.json": "145053bba8679909325279991d1249eb9aff03eba88441be921ba3324bf28cac",
    "wave82/review/roots/verify_results.py": "b93d5be3cf74e9a10312b4152f276287fe1058ca48139ec18523545aca7482a0",
    "wave82/source/SHA256SUMS.txt": "a48a6d5e2cf766a7a8f39cf684f1f6606cdbf2b106fbf72c4a21ac22c5a5428b",
    "wave82/source/W82_SYNTHESIS_AND_PROOFS.md": "f28ec4bc0c6c8f64523a7791a40b455e1fcb4da478b8ec21908ffd56cc11fa62",
    "wave82/source/WAVES_48_TO_82_DELTA_LEDGER.json": "857b378d873b729000f50d5b27771641a5d4cdd99ffc7f11c33fcb9a45973c63",
    "wave82/source/external_preflight_w82.py": "8febe1b4f952c4d9371c8635d17bdaf23b1f681bf04945c1355be26e20415124",
    "wave82/source/run_w82_unified_gate.py": "6bcac125c82421fecdb7a573d670aaf9fe94733de760e7da5bc46815ebad7994",
    "wave82/source/w82_gate_validator.py": "b8ec32973e23904c149209c40ffdd39ca4c1eab7da61468216c84e9292f27cf2",
    "wave82/source/w82_t01_78roots_and_8exceptions_closure.py": "28d92a6f6cf71e35040398688337295b9c010ed3fc2d98b2a35448cb0f5d3fa7",
    "wave82/source/w82_t02_cover_8_11_13_4_crt_bridge.py": "5ae66bcccbda5091b90ee87fe3e509ff2610bd5945349cbfd8a0eb04e3a7dd48",
    "wave82/source/w82_t03_ge100_overlap_pilot.py": "018bcf39b7c9c0f71955cb85533e2a94c75c7e455abec8471225fd38fa45a8ea",
    "wave82/source/w82_t04_m6_genuine_capacity_and_w128.py": "b9d4e59db249fd60aa018a55cf735243e770e78ba1b39d8986518a8f8184d60a",
    "wave82/source/w82_t05_ap_two_residue_and_q17_audit.py": "50e0d03bbef3be0121af54efde5b23fa3cde9ae798175e0aff8d67a7e8758e9c",
    "wave82/source/w82_t06_m3_m2_canonical_audit.py": "475b9d7e496cfbd1df50ef4899ea7b55cee8aee9497e9b3bfe1d11eb42aeb222",
    "wave82/source/w82_t07_s19_ge100_provenance.py": "baf220d67a401cb718508ca7340e28de41396be66fb76c84a0b7d4ef666152d8",
    "wave82/source/w82_t08_gate_selftest.py": "e0ed9dc67ab26046f7f03709a84b4122689d57d863b54b78ce81b8eee1e567ec",
    "wave82/source/w82_t09_scope_certs_and_w81_manifest.py": "859dc072c518a9134ed45a040fcd909a2aeebbf273898d6bcae1dcdd35c9fab2",
    "wave83/review/REPLAY.md": "c3528a48cdd9d8002907c7576b6c3c9488f70b31b52953dd3ae153dd3a1b6aac",
    "wave83/review/SHA256SUMS.txt": "38539c9513e7e607ab31c9500202d7a2a6fe76ecc3763df338b7578db58e8364",
    "wave83/review/VERDICT.md": "3fcc6839a52602b047c5b7e5766c0b7c84b8cf80419c6baeaf9650a958f56aa9",
    "wave83/review/canonical/REVIEW.md": "a71ed7a9e61c9a3ab8b51a799590c811a4b0260429c20d355a29e61249d10f22",
    "wave83/review/canonical/char0_sympy.json": "dba0d553769c54934c7a984749507add8c3111e1055064cc8233c43cd5637d76",
    "wave83/review/canonical/direct_rank.json": "32f67ce5936af7ee1e2dd672aa1bb6b6192c37e9c008341293d7b3c1fa8ac57a",
    "wave83/review/canonical/m3_cert_peer.jsonl": "c6f9e161ea8a97019bbac39c7f6a1c70e06ea9ec99cc364794639c963884638e",
    "wave83/review/canonical/reconciled.json": "88a01c425d38290d238e256a51323ba7aa553e206667b2599742f6fa2b9b7cf8",
    "wave83/review/canonical/t06_live.json": "a3efd35573fbe781c30bae56c0748172d770ca8612cd5ae641b3a57974d6938b",
    "wave83/review/council/AP_PEER.md": "fc7da441a1dac24b2a77b9f21fc187508d8403ca0578ee7c0688613c9649420b",
    "wave83/review/council/BRIDGE_PEER.md": "f8659d3a569cc8eb8be677d2c632e03078b912f8c43a7862e7947741799a20b0",
    "wave83/review/council/COVER_PEER.md": "3fde2be3a1dfa112ba41fefb3268ca0834480eee68e7faa0435e994a91c45d9f",
    "wave83/review/council/FINAL_COUNCIL.md": "734c9625bc298c58472d4c57263443142b194475e03913fbb1429f7994f20e90",
    "wave83/review/council/GATE_PEER.md": "ea59ab89774076fea986b076045f071d299f7657d07b4b56581a68f7668acd8a",
    "wave83/review/council/GE100_PEER.md": "7e4b16155034f3009b412ae308ae9f35af9a17fffbbc5b4a18661736ab227fd8",
    "wave83/review/council/ISSUE3.md": "66e25fb7e35213dd1fbbaf94b6ec9942f6bc6762b7a41c6936f60b9c877faf14",
    "wave83/review/council/ISSUE4.md": "a2895f5244f647ddd9d9ada01df1c1fbb2aa3c96e7c2773731827edf736554b6",
    "wave83/review/council/MASS_PEER.md": "83608a495aa8adc0f4fe077d2dca6e9f39842a02599df73bf724455decb9cd90",
    "wave83/review/council/NEXT_PRIORITIES.md": "07b84116a7ae1b133f4eed731c8b80718ee208ac74170d69696295099685f3d5",
    "wave83/review/council/ap_allprime_peer.json": "11d093abd93d24905595ad07c93ccbdb5573b19b79fa16abae0fec362ed70725",
    "wave83/review/council/ap_allprime_peer.py": "b39600f08c15ee9e1eade82083aa0b1d00865b23bba01f1e33e46f210063cf92",
    "wave83/review/council/bridge_peer.json": "cb6042307bcbc283f1e96142e46c4a4a1808dc67afd342bade0855928881821d",
    "wave83/review/council/bridge_peer.py": "4e55b230a18533c8a2f0b53db0d5bfff9a2f7c96dd43bf399aae9e12b4c16bc6",
    "wave83/review/council/cover_peer.json": "3f7cd3f6a547f97190282dacfd2a5c8853df0268d24e39f8aebe8c14573fa745",
    "wave83/review/council/cover_peer.py": "ac1bc3b295c6e257f30e691d48b7fb5a5e9c6cd217e552ba1acd3b8b99c6ad1e",
    "wave83/review/council/gate_peer.json": "0f89967d153e12390bb28f2363eb7c59d8987646d80db5f3eadf6e3dabbb7a8b",
    "wave83/review/council/gate_peer.py": "c0e6369f677996e44296c1adab41a03e34e17ac7f62336f1687dcf380d7f4ddd",
    "wave83/review/council/ge100_peer.json": "1e9de47938a896951e30fc598b4607c05acdeae8e7afbda29150e850564b6b61",
    "wave83/review/council/ge100_peer.py": "af5a4a7aef49f2f9e5d40487433114a146eaa6be4650a93e38e1bd5737d2fc75",
    "wave83/review/council/ge100_peer_gcd.c": "1b00ea90e9d87fb49ac00e96b45266242362d55d899864be7ef31267f9c4a66a",
    "wave83/review/council/ge100_peer_gcd.txt": "294ea48d7137def41adde61abcfd57b45d67412d0b887ba9117add2862687102",
    "wave83/review/council/mass_peer.json": "35549a1716e6150235c42672f471549fe87636a98e753ae69d78a600962f66e6",
    "wave83/review/council/mass_peer.py": "b7d301777f726909580d8c279fc94be0a61dd5bb1dd09af48749f73c11d9c417",
    "wave83/review/cover/REVIEW.md": "6bc02a21540f4a331c17cd72db7b2d0307ae5f3a5fc1803d12ab8ecc7524269c",
    "wave83/review/cover/independent_cover.json": "8640a453bbbf476156780de205d283f09a9372ea12479f8b0a872e13eb409787",
    "wave83/review/cover/independent_cover.py": "e17a2f3411f46cb29bc413018d65d7a116e94fae020b8ad2aa2ab4ac9769dab4",
    "wave83/review/cover/t02_live.json": "40fa9fe6935c12c4c6803db5b78ed1cb811825eb377b65c8287d6e4b764c54d2",
    "wave83/review/crt/REVIEW.md": "a6ef71df514f685db562b7fe53bcb4ac5d62cb64159f7473d55bf680d1eb4485",
    "wave83/review/crt/independent_crt.json": "c5b4ab5a540b7dcabe97cde8cfe0d93819d5f1e1245a0c0f06cde8aea0b676d9",
    "wave83/review/crt/independent_crt.py": "cb0d482656f3d5fac0daba43e5e795ea45747cb7826a6a3294aef3cf95dfd637",
    "wave83/review/crt/t03_live.json": "733d9ffce105cc25c27f56a69dfdb1f617821e028990b56599108965bbf6325c",
    "wave83/review/gate/REVIEW.md": "89e0adf698ce3f2d9ce36e31d84f5b6a4af70f6adcd45dfd881c4acb75e656df",
    "wave83/review/gate/independent_pins.json": "f480059a79383208da4587a3a8482dab3fb58517329c494dd2e4380e7e00e2e9",
    "wave83/review/gate/independent_pins.py": "ad40689c1e237f93f86f45db1cb6d044c426b21fc84e9d457ef07ef40e587c09",
    "wave83/review/gate/t08_live.json": "031b6f178ac4a133ee59c6c35ead95ef66862ce7a9fb9210185b2e85cf3453d3",
    "wave83/review/gate/t09_live.json": "241e611970ba4e62a9eae64a873f4bf2423f48d585302746b2e6276a1eb04413",
    "wave83/review/ge100/REVIEW.md": "309c40002ea2817119a360611ddada15abc46616fa8abc99f8aa598ec657f2cc",
    "wave83/review/ge100/direct_gcd.txt": "294ea48d7137def41adde61abcfd57b45d67412d0b887ba9117add2862687102",
    "wave83/review/ge100/ge100_census.cpp": "27d026b446bd93687e1c9c67b09fc8597a987bd561c3f51dd47d9c30fa70d4c6",
    "wave83/review/ge100/ge100_full.c": "078de2ecb7af72a9845f0f66eeef482f975a50d8d1c9becaa8a826d42a129e9f",
    "wave83/review/ge100/ge100_independent.py": "d69f2ddd5cc88841cf91efbc3c3e216cf07cc5152cb7954bba3f21bbc41c6608",
    "wave83/review/ge100/independent.json": "5748575e708ae5d46ac6b0b2e30b669b66ac62007d98cecfa7eebda89137358e",
    "wave83/review/m6_ap/REVIEW.md": "c37c39ae72a7d966bc6134cf8bccd1ff0861626bf83d5120a12b9ff33f40f6fe",
    "wave83/review/m6_ap/ap_all_large_prime.log": "cefc56d78975a4bb7596ecea53cfb749ae340a1547563685441a73a0229f8008",
    "wave83/review/m6_ap/ap_all_large_prime.py": "30233885a2c0ea36bc2f12b243c98e2728921c427fd5bb18d883cbee5876fc83",
    "wave83/review/m6_ap/ap_all_large_prime_k1.json": "5f2c19f0b0c128ffc5aa3a1c4f0e041415ae95105d3e28acdef05b79b01aa9d1",
    "wave83/review/m6_ap/ap_all_large_prime_k2.json": "377d4eb754dd08881bf202468556f5052b6eb2bacf279de04620cc5295fb3ab7",
    "wave83/review/m6_ap/ap_all_large_prime_k3.json": "381c8ac3b2c28c62c90b06a1c9c6f23adb42fd6d4e085ab128949c09a53b6f26",
    "wave83/review/m6_ap/ap_all_large_prime_k4.json": "afbfa0bfe6517e3f7d07145896ec9c78842aefabf99b1e44bf03d31addeda708",
    "wave83/review/m6_ap/ap_all_large_prime_summary.json": "51c36cb8d1f425c383b709b542e4acc832c800deed008c096b18b2eeb4f303de",
    "wave83/review/m6_ap/ap_alternate.log": "40ccc4e5576c8e0269ed69b6984c3cfdba951069712723ff8697dfc653552bb0",
    "wave83/review/m6_ap/ap_alternate.py": "82177045d165f06203d4ad6ff8552864e5b41f11e7e0eac5e1da15b492937522",
    "wave83/review/m6_ap/ap_large_prime.json": "c3eba4764115c2ca0adbb60085fa364aaa362bfeeeb8046449a62ac75995c899",
    "wave83/review/m6_ap/ap_large_prime.log": "2324a0071a3c3092b907991c7268cc56495d8a440112da0c5d7fd8d2f24b4db6",
    "wave83/review/m6_ap/ap_large_prime.py": "8044d54f72dbc07bed6f89917708aa1554540130f3ef621e1f4089604b29b667",
    "wave83/review/m6_ap/independent_symbolic.json": "6daabd20544536b8a544de807e7728171ddc438fb96222b20d7cdfd76e7a334b",
    "wave83/review/m6_ap/m6_alternate.json": "32aaf392cdfad3a637bb488ca23fc1cf9a6f5abcb0791c247c6e5ebd6f6152a3",
    "wave83/review/m6_ap/m6_alternate.py": "f91ff5c7bbb0cfe3fdac6d74acd731c5a8f6da1c5cddcde09233a497f71a9b96",
    "wave83/review/m6_ap/q17_cert_membership.json": "788fcd859ab7de339a1670ecafdd8fb649e2da638c96d4df62a3b9cf683af001",
    "wave83/review/m6_ap/q17_cert_membership.py": "23ab992813ce2307cc1fe58e2d87acd1bd22cdaab96161193cb4efb4526f7558",
    "wave83/review/m6_ap/t05_live.json": "f6b087181ae2faf429413cefe25893a84565195c39e5a2eb2faa3ed558ee48a4",
    "wave83/review/m6_ap/t05_live.log": "12c73566ead581c99f294bc06734047fe112f44877f6e8a6fb4a121fdc539e0a",
    "wave83/review/preflight.json": "1bb02662dca60d37ec3cf01cae80cad4134591321d155e37254291ac4764c9a5",
    "wave83/review/provenance/REVIEW.md": "9c476f745335949360c2a1668ed8c2025d17faf5fa1f8a6aa59251e9a6f0c9ec",
    "wave83/review/provenance/independent_provenance.json": "4e458220c045d66745fb96d4bc088c1b57ed24be063ef2c17310dcb6e101ab8d",
    "wave83/review/provenance/independent_provenance.py": "6e9d10dfbbeddb87c1cfe8697d01a13ae851ebccdee6baf888ed1a46a3d9e739",
    "wave83/review/provenance/t07_live.json": "6dbcb46e3f5e0e03b15f6237dce71b0eeed83b551fcf9f63fa7d3cac63031b0c",
    "wave83/review/roots/REVIEW.md": "61ca798c47d88f07cc172cfbf49b19a68eb7c92da30f3366a2be4f5721fe8ca0",
    "wave83/review/roots/independent.json": "73e872d09a71285e9a4a0d4218f80a6c7ab8e75b636ed870af5b083a57055b6c",
    "wave83/review/roots/independent.log": "8da7958adf77e5789c63cf995f03f79aad8a861502eb88987c5af6bda08a89ce",
    "wave83/review/roots/reconcile.json": "7a36d2f019f9881e4a148d762b721ff93f014ffc1aaecdd1cb0eb3fd0be25cc3",
    "wave83/review/roots/reconcile.py": "ce509b5ce42583fe7835f21875abf3cfeb5ff911dde6ceb8416560e2abba400a",
    "wave83/review/roots/specialization_roots.log": "86da54a362b6c457986799b29481e9530795a5e588ad7fe9d01434bb9809bfd4",
    "wave83/review/roots/specialization_roots_fresh.json": "1d7e7228ef42d421e6366098fc858fcec72d1a2382a38613847a83b162465551",
    "wave83/review/roots/t04_live.json": "fe6d822f66ae16e77f6c70f0a7c7aa4183bcb15fcef3f8471ad90982ba070f1f",
    "wave83/review/roots/w4_peer.log": "86da54a362b6c457986799b29481e9530795a5e588ad7fe9d01434bb9809bfd4",
    "wave83/review/roots/w4_peer_fresh.json": "d277882b5a4861e8f70c9ba6d4938e79538ce7915ab7182ef6ddc577b7b8270b",
    "wave83/source/SHA256SUMS.txt": "cecdf13ac0acddb0e8a5e697587d0d76f8689587c9e36945a6ec5fdaf8e63409",
    "wave83/source/W83_SYNTHESIS_AND_PROOFS.md": "e5206514869dcf984359cb7e2f637973c9795ac89ca461042f582707c70f5a1f",
    "wave83/source/WAVES_48_TO_83_DELTA_LEDGER.json": "e8ee8316236d8b3c7f084906cfd3225039201e0f70a77f0b397a3a58ddc8c6af",
    "wave83/source/external_preflight_w83.py": "2ccaf331d74e376cee39bb8727d2309023c852f063c299507314fbe5215f691a",
    "wave83/source/run_w83_unified_gate.py": "4f2f8464921d12d3a4246750c21a114da1c63cd660b3e82c4cd8048dd490b1ce",
    "wave83/source/w83_gate_validator.py": "c70f8a583deb4d1203ac687ebdf886217ab2b71484ff8430049b14e5ea5eaf67",
    "wave83/source/w83_t01_ge100_batch10_full_gcd.py": "39b41526d544907c04da2aad508e801dc79cde0d68ed48264b9a2e640a091dca",
    "wave83/source/w83_t02_cover_q17_fix_and_unimodular.py": "382ef307044c088dd2f4c285cd5fbe93487ce3b26aed4734bf8bddd84d0575c1",
    "wave83/source/w83_t03_arithmetic_prime_crt_bridge.py": "89144b35b00b77a5c19892daf91d7bc72afd3f5d05398968e0732de198fd7522",
    "wave83/source/w83_t04_78roots_74_4_0_and_rank2_witnesses.py": "ccd145a430d27f30d101744b80f197b0e68606f25c6084e0fb7a6a98c2c16b51",
    "wave83/source/w83_t05_m6_2136_and_ap_regression.py": "e0e7d031c4e42d6899ae3def3543422aff4e9cbc580ec4de1e46a26a3a6c527f",
    "wave83/source/w83_t06_canonical_m3_m2_regression.py": "70072283e4999fd0453a1359bba22e3fa9189069c34935045efea83c351795aa",
    "wave83/source/w83_t07_provenance_and_issue3_audit.py": "bc5a26de5d9f298938c7e5b90a6f797d5c2a0b9801408d6b86ac33c7427cb2d4",
    "wave83/source/w83_t08_gate_selftest.py": "9867306280176dc99c421f359051d0c650e77c5fd38d2103110debcb528d8527",
    "wave83/source/w83_t09_certs_and_w82_manifest.py": "1300a3b1dc762db35a1941b7a0f5c078ee4a4a1ed4fb070c6648c8409b74546a",
    "wave84/review/REPLAY.md": "e18909197677cf15f0b35faa226eb79323027db3fbd909655718848474ea8ee2",
    "wave84/review/SHA256SUMS.txt": "ecad5386cedd18ac4e2f57494234ce004163f2444285e58b31e9673fc6af5f5d",
    "wave84/review/VERDICT.md": "075517eb77ac0e949e858e5f94c1a35ce9ec5d368dfb74a43d96351280a769da",
    "wave84/review/ap/REVIEW.md": "4e2722f07a6a16c3747ecb5251f1d6f9cdd461f33b9a504f38ee54579b08eef2",
    "wave84/review/ap/delayed_tilt_peer.json": "13c8264d7c666280d736c293a58d344754bd4c1c6537f72f7bbf8057e09bf4b9",
    "wave84/review/ap/delayed_tilt_peer.py": "ac7168254ea3f66a3a5bb40c4748197bc2878041437641fa289559c865f73d0c",
    "wave84/review/ap/m6_alternate.json": "32aaf392cdfad3a637bb488ca23fc1cf9a6f5abcb0791c247c6e5ebd6f6152a3",
    "wave84/review/ap/t04_live.json": "eebb116b42ef25dc90dbaef0487cf0a1b782208883e3dcb1782a5069cc43588b",
    "wave84/review/bridge/REVIEW.md": "0366b00d71509c4ce9dc75e74afa4ae6a407e3248d800c1b59ff949bb138b066",
    "wave84/review/bridge/independent_bridge.json": "9fb523f6a1806fcf2c3d0ec8dd6c6e9bba6b53247cd6a2d735479d77b81b2e7c",
    "wave84/review/bridge/independent_bridge.py": "c9c817d4ff9a512fc8017b8da400dbb3d82d5de1356ee5248e22609e84931ff5",
    "wave84/review/bridge/t02_live.json": "1053611dc9451f10f1bf18b7acc81028a7ac7f85d4a91b2d0f88e28f05efacff",
    "wave84/review/council/AP_PEER.md": "3c7cbd68e3a3747dbd07964d56677a105e9a05f5edca4f1435a56f5f49b2f634",
    "wave84/review/council/BRIDGE_PEER.md": "a3513269bae98facd8adf65221bebbd29e9eb5219a66ab03cbd3b06429f49764",
    "wave84/review/council/COVER_PEER.md": "b0bcce343a364f50055c92486a4d051513e6aeac7fd329185a9659e0a1008e78",
    "wave84/review/council/CRT_PEER.md": "78f2d28be20509a697cd52fd8d19e2b7d8a8a64c88b5db11497a862464466b7c",
    "wave84/review/council/FINAL_COUNCIL.md": "da4a45f89ee32340b5d11f4ccbd7c2a107cdcb12768fdf94a9c35b05b1039a22",
    "wave84/review/council/GATE_PEER.md": "2cf8aae395f1e8ba19aa90b33df174711a4bce27f5212047c9d05554d6979bb1",
    "wave84/review/council/GE100_PEER.md": "f0ce874765ca804da38ebbf1a4ae0d24a7c87cb62913ee3600e011b9518a6622",
    "wave84/review/council/ISSUE3.md": "78d7a371ab36ad18076b0b92d2dad39eae1fa3db3a374be59c1d5df241204292",
    "wave84/review/council/ISSUE4.md": "7b5171548e44a7b268da8a9ce4468ef866b97d878fd06dc57c5236f86ae7c8f9",
    "wave84/review/council/NEXT_PRIORITIES.md": "107513e5d6a44edd176cfe5c0a02f17899ffbc96af8013f64206f36793a6cba0",
    "wave84/review/council/ROOTS_PEER.md": "db7cd3598c5d664d9f8064da9b80df9b1b0bd6912e88943c177ee6682e8f219a",
    "wave84/review/council/ap_delayed_council.json": "62613fc0c7fdece204bfd72f07b2ebd70ed6230021e1d87957f1c35f12fe6641",
    "wave84/review/council/ap_delayed_council.py": "deb3bcba493600e66ecddf363ffba7c632481289739fe52aba4edc5f8d060418",
    "wave84/review/council/bridge_caps_peer.cpp": "4d3207377851bdc13feddd1bf8eb85aff356ac47c80928c2ea4df2901e3922d1",
    "wave84/review/council/bridge_caps_peer.tsv": "9044cc72f56c4021ba8b3a34114684cc3a772f5971fb3491d6ef00db672beb64",
    "wave84/review/council/bridge_fiber_peer.json": "ece9e93ace0832b34450c1fb60449b6634f582cbbae329c54d745cfccb873ff4",
    "wave84/review/council/bridge_fiber_peer.py": "cedcef863411c5fe01adf351d97d0847d3e59c3a4c48f2ac61504d75650840f1",
    "wave84/review/council/cover_peer_w84.json": "bd5eea6e1c0200e3cf8694fb579523615b878f81cf03c989ce39658d8f09c16c",
    "wave84/review/council/cover_peer_w84.py": "93dbcd94c57d15475dddde83bbfbb07a0ea16df819eca25a4e10212504898f10",
    "wave84/review/council/crt_bounds_peer.json": "ae8374bfd890366b93dba812418cd616b12cdf9bfe1b161b9f5cacccf929acb3",
    "wave84/review/council/crt_bounds_peer.py": "806d8acad088d8e889709a9c1f28ba4a7e39b6c8d78646354622e4d3c7b58cab",
    "wave84/review/council/crt_census_peer.json": "a286be250e10861e2918ab4a01dd5f51a89325981186a7127d3b8a89fcdb0585",
    "wave84/review/council/crt_census_peer.py": "fec206c4262eca1e498a45b9753669e9a0bd785512b4bf101a15c1794378bf3a",
    "wave84/review/council/gate_peer_w84.json": "de35916690ca3cdd6cd162bfb2734d8fe8ccf7e997441c43c86219f9f1350f17",
    "wave84/review/council/gate_peer_w84.py": "209b188be4e6d8cf8672065b5bca4bbfdcae51b3818fff243bb4947f0fa86d43",
    "wave84/review/council/ge100_peer.json": "95065526537e41bb832e2d4b51260395c34ace32f4c6d116d9c73941f585a815",
    "wave84/review/council/ge100_peer.py": "6ddb9966bffe5906833ac56d88c4697a277ab9144f8dc337b408b6160a77b0e6",
    "wave84/review/council/ge100_peer_gcd.c": "77d26f489673532ab0605f27f7a0c674f0eb8d6a395e1654a6916a5c9ae5557f",
    "wave84/review/council/ge100_peer_gcd.txt": "9c502a81dafdfb0b7617cbb59631ae373825bc5df63c8271361fc11341d989b5",
    "wave84/review/council/roots_peer_w84.json": "175bae687476afbe34f3a4393d040117c68de334f9ec5dcc875d4db9ad03f4a3",
    "wave84/review/council/roots_peer_w84.py": "bfd57d9745c4897f5e3a71e1e64cf28877fbbe12076eb2455150cd1e1e879379",
    "wave84/review/crt/REVIEW.md": "f9b45a6df34198a32a6e3cd9e710e1884eeff2da1c68715cc973dadbe8431987",
    "wave84/review/crt/census_peer.json": "4bf0de0606746cd4219296e51cd441dd94e2949e63361673798ac6289e9a0ab0",
    "wave84/review/crt/census_peer.py": "4d278277c58a9a504d01f9fb7faa61d258e36b5812eadda0bfa6a1ad7b8029ce",
    "wave84/review/crt/local_peer.json": "3f7cd3f6a547f97190282dacfd2a5c8853df0268d24e39f8aebe8c14573fa745",
    "wave84/review/crt/primitive_two_moduli.cpp": "36f6a41b5bf036cb5911be7958be855df4f5cd243ff57333a4408e04ccbef59a",
    "wave84/review/crt/t03_live.json": "4145dc9a73893118b254153e051dc148c8d13e9582cae8427f3c792234fda647",
    "wave84/review/crt/two_moduli_bounds.json": "2e5a142485d8b90d1bd4ce3456b114fd489cec79dc01e3c883a7a6ed17594f5d",
    "wave84/review/crt/two_moduli_bounds.py": "79879a8e50f66e4bd0d7a0159dc3908e00f224e6c138226b4991889f21a2e42f",
    "wave84/review/crt/two_moduli_k500.tsv": "85d7e436519971adae005ce29f57f124f94fadda814a0a4ac766417e6c8d2070",
    "wave84/review/first_preflight_failure.log": "b13d38937dabd4114eed37a8c2bacd51c7d61c872cd7406dea311989f5c579c7",
    "wave84/review/gate/REVIEW.md": "ff8510dbf10f64466c5c155bef80d3147d9b8450c01e7b45374f827f9a3919bc",
    "wave84/review/gate/independent_pins.json": "a9990c414be21ba7dd9b183bc7ed0575f9ee591147ca6cabfeec1b4c425a93b2",
    "wave84/review/gate/independent_pins.py": "98ab35a3b152676c9a4c6bb87224a88da0ed9779a6ca4f7a08ff1314b66933da",
    "wave84/review/gate/t07_live.json": "1fafa62c697e6fe4126a7112702bcb312fa61ead2cf8b634e14aa3dbb4da5fd3",
    "wave84/review/gate/t08_live.json": "98bdc1b8790d2f173750a63f3d404a5846046b57e539e33389a94976f57e16fa",
    "wave84/review/gate/t09_live.json": "43464cd79d99bb04527211ee0ed9b6f4025758c6a68fd540a8cb933ec2a34cfd",
    "wave84/review/ge100/REVIEW.md": "725f746e6a42734e82fd2fc9608537246f37f384c549d63590171377b32e2f7c",
    "wave84/review/ge100/direct_gcd.txt": "42b3903ba06e5bb7489757e9cee82d60767ed0f09601bf1acbfbcc4a6712580e",
    "wave84/review/ge100/failclosed_tests.json": "dd95fca035d2f512729e8136ed0e5b3b0e38e836d5f51bc2ac2d9e538ebb6075",
    "wave84/review/ge100/failclosed_tests.py": "7b2f35fedb74d0d447e6c38bd4955908330a0ede7c8f8af074d41289221855f2",
    "wave84/review/ge100/ge100_base.py": "d69f2ddd5cc88841cf91efbc3c3e216cf07cc5152cb7954bba3f21bbc41c6608",
    "wave84/review/ge100/ge100_census.cpp": "27d026b446bd93687e1c9c67b09fc8597a987bd561c3f51dd47d9c30fa70d4c6",
    "wave84/review/ge100/ge100_full.c": "078de2ecb7af72a9845f0f66eeef482f975a50d8d1c9becaa8a826d42a129e9f",
    "wave84/review/ge100/independent.json": "29af277b2bebdd0d81954213285645d36067dde17e2584f321c7d3d9da9fafe7",
    "wave84/review/ge100/independent.py": "d64cdb36867e247a7ebbf774849a2b8b62b62a17e2670071b47f336b401f9c15",
    "wave84/review/ge100/targeted.json": "e311438f3a0ed9ee54da94f4768dab6231407d346a1f7539efc262fb552de397",
    "wave84/review/ge100/targeted.py": "29858acdffda2da71b355b224aebe9c613d9fe460281caa3955b084321f428c1",
    "wave84/review/preflight_static.json": "fc2e531dccac9719490d64c4709e0709a02c8ef7ec5b63d9edfbc7c9b154c8a1",
    "wave84/review/provenance/REVIEW.md": "835d338c4a56ed2c5a9a94371618fe1a1d65cfbef9e5df13e433d46a7d300553",
    "wave84/review/provenance/independent_provenance.json": "e2e672e7a1cb283cc81fb5b3296858fa79ece8d670af64a45c0bb7d517a92e8e",
    "wave84/review/provenance/independent_provenance.py": "68f53e2ef33e5c55e3c19c6b844cfa07feaab609c187542d500d91f760c056dc",
    "wave84/review/provenance/t06_live.json": "59beb7f565302f89638e764dca982cd2dbbbc65d8608953fc19d32f45cc18419",
    "wave84/review/roots/REVIEW.md": "86480ea5f7ff396a3bb77ad65640c4c94dfe360783ede065d3efff66479e18f1",
    "wave84/review/roots/char0_sympy.json": "dba0d553769c54934c7a984749507add8c3111e1055064cc8233c43cd5637d76",
    "wave84/review/roots/direct_rank.json": "32f67ce5936af7ee1e2dd672aa1bb6b6192c37e9c008341293d7b3c1fa8ac57a",
    "wave84/review/roots/independent.json": "73e872d09a71285e9a4a0d4218f80a6c7ab8e75b636ed870af5b083a57055b6c",
    "wave84/review/roots/independent.log": "8da7958adf77e5789c63cf995f03f79aad8a861502eb88987c5af6bda08a89ce",
    "wave84/review/roots/inherited_direct_witnesses.json": "fe4e49425436e07e96c12357dedcbdea761b3e80651153a1e6939b3cf2a5f868",
    "wave84/review/roots/m3_cert_peer.jsonl": "22fa28fd79052ceb9a7df5c84a5462007344f046541d6a565c376f08a316e118",
    "wave84/review/roots/reconcile.json": "b5040bbc1f2712cbb5ff1a911ced4f0c3460fa21d4977e8c623f2b02397cc98b",
    "wave84/review/roots/reconcile.py": "d87185fbfde7ae014d2558accce3ce515e4f92b4d64e67ff29da14d24f2c3cc6",
    "wave84/review/roots/specialization_roots.log": "9c5dff21ec7e08e7ccf0afcbf2fa6af44d1930e0bcacce18d0d39004f7831c6b",
    "wave84/review/roots/specialization_roots_fresh.json": "1d7e7228ef42d421e6366098fc858fcec72d1a2382a38613847a83b162465551",
    "wave84/review/roots/t05_live.json": "554c5e9ccd4c2024f914fe290e768a30fc3b27e967143203858605f7b617a7a8",
    "wave84/review/roots/w4_peer.log": "9c5dff21ec7e08e7ccf0afcbf2fa6af44d1930e0bcacce18d0d39004f7831c6b",
    "wave84/review/roots/w4_peer_fresh.json": "d277882b5a4861e8f70c9ba6d4938e79538ce7915ab7182ef6ddc577b7b8270b",
    "wave84/review/unified_replay.json": "46cf48752cd2ee5d22a02d4f1a57f1dfe1a67ecbe5b5e46b4754e6c0f5095c17",
    "wave84/source/SHA256SUMS.txt": "b3b873b9e33e2ba300aff447a8bdc0ad2655fd0de43b01e42e306f944e7fc957",
    "wave84/source/W84_SYNTHESIS_AND_PROOFS.md": "0426796860ce9f0c47933e6f895c5827bd152c29e475fb0de25d2b921aec6d3c",
    "wave84/source/WAVES_48_TO_84_DELTA_LEDGER.json": "60b9afc42d7a795c7aefbe4c9e662318f8e07f206df8f38f6cfbc92571f05c16",
    "wave84/source/external_preflight_w84.py": "51a87ced8ce3a13766173bdafd2787a607538b339b377ed3dca3401ee1cf8c7f",
    "wave84/source/run_w84_unified_gate.py": "a6e4ade85e2051b0b5b434e2759c84c330f9fb1206764e9d5c9fd9f11620e151",
    "wave84/source/w84_gate_validator.py": "83d26d1df1d4cb982f93721c415d2f032019f07865cf7937bf0d18c17e9cf8c8",
    "wave84/source/w84_t01_ge100_batch10_failclosed.py": "cb8474b80221e24ed1ed75be9e13e01e8b20ff42f31d6966146f1c66730da56a",
    "wave84/source/w84_t02_arithmetic_bridge_k_and_nondiv.py": "804ad0fcd986a6f1f2c00d0c6a046657c3435eab1fdbb72b5ddb1b891886abcd",
    "wave84/source/w84_t03_two_moduli_crt_compatibility.py": "ac43d349012b5b80b84187db8ac5cfed83918fb9a132e929a70ae04d80d1a26a",
    "wave84/source/w84_t04_ap_allprime_and_q17_membership.py": "4f1321714fb1d2b2f1838e49cce03739548030aecc1b6582f41946992effcfc1",
    "wave84/source/w84_t05_roots_74_4_0_and_canonical_m3_m2.py": "2ad5b8bb16c7e055bc1dadf7e6657591305474d7dbbda7ebdddd3362d46d8eb4",
    "wave84/source/w84_t06_provenance_issue3_and_w83_manifests.py": "a23a1c9942445a9133ab3757040c3d2b92fcb3fa9a1adf9bdaf292eee2a8439b",
    "wave84/source/w84_t07_certs_schema_and_governance.py": "86663877a23140fa05fe7dea31e6486c89064d73923e3ebe8dd4863d06b21ddb",
    "wave84/source/w84_t08_gate_selftest.py": "bc92bb80fb234b86a249caedda2c07a0b23e9cac90a8ac9dd52eb9daba725e71",
    "wave84/source/w84_t09_cross_track_reconciler.py": "2d956c89de77bba2b452df5aceb3556a051d8d0185ab36b53b93063de24c750d",
    "wave85/review/REPLAY.md": "e7cb6832a37115187ef53e6e14a5ce668212eec90c5805f02298b8a35556de67",
    "wave85/review/SHA256SUMS.txt": "73d316a3dc21005aa6066e05f352f1149298e0d8a8fff174f4262c7e275a1dbe",
    "wave85/review/SOURCE_SHA256SUMS.txt": "0066f212e5dfe2c483e185fa31aadbc038c14f18a3324b183129d9a98233fcac",
    "wave85/review/VERDICT.md": "e6f697a7f2ae6dcc9d795a9411360a7c83b0038748542f014670b5f231dbee6d",
    "wave85/review/ap/REVIEW.md": "263e4d5ded7672efa3917caedd9f7334cb8f8744df9276d8b5fcf5471ebaa7ab",
    "wave85/review/ap/independent_ap.json": "046d5272a12209dd9bb0772d36b3a930565c76fd9fe8f4f43d69e4423ccc9b7c",
    "wave85/review/ap/independent_ap.py": "a2a4bfc2fb7cfdea67ad262a55c7f022ba8bf1a4879488f126f9163661e87b6e",
    "wave85/review/blocks/REVIEW.md": "eaa77b33f72bd33bbb5019a115b1c0df25bd14a8454589b054d4e041245737b7",
    "wave85/review/blocks/block_math_checks.json": "874932d6e1679a3480eb50a6602949ec32a1fa8887a5101e7f8f2a33709d361f",
    "wave85/review/blocks/block_math_checks.py": "e0bfde46346a30f3c04015a8f6029210d72b8247226f0a3674929204e4270982",
    "wave85/review/blocks/independent.json": "3a3c1aad3e9f1edcf263e6443aab21c85e71d29ce1094efb36f819785fd8ff9b",
    "wave85/review/blocks/independent_blocks.py": "3823865429a2ac6eb916854b05fe6c597de95f13dbfab1d99b5b5c1368b60a16",
    "wave85/review/blocks/witness_orders.json": "676a01d15a6e88183bc009cc28e2088a105dae7c95fb9929909459433357cf04",
    "wave85/review/blocks/witness_orders.py": "f6bb12180b35477a47b4ff973157054e64bf8bc318583f3fdd75efc76dc30885",
    "wave85/review/council/AP_PEER.md": "0cd9d0f55149a5d2391b15c6f9d1b9761c57f137344111425924ff1f24cd9925",
    "wave85/review/council/BLOCK_PEER.md": "274e6e46ebaf671e54b2fabbb907c9d7f30899d7d327a79c1a9bb7635d1dee7a",
    "wave85/review/council/DIRECTION_PEER.md": "0fc0a14930b6599e3aabffea82d58263a6156cb2c0becd6e4c314dac0de2bfda",
    "wave85/review/council/EXTRA_PEER.md": "4d133493bb73f3e955d46ae88a1465ce351eadce8c690725deae48ccdbec4e0a",
    "wave85/review/council/FINAL_COUNCIL.md": "3bc579383d4cd4f53503c703fefa66bbea252cc231eaad73e3f92c3dbfaf592b",
    "wave85/review/council/GATE_PEER.md": "17aa81eb01d310d2103d322b6c0075edfb627a190fb29a95da0417ab3abe1ced",
    "wave85/review/council/NEXT_PRIORITIES.md": "d98bbd65f2d4a2cce881a19b86a7c4dac19360ff20eb43227a2439243cd4ae00",
    "wave85/review/council/PROMOTIONS_PEER.md": "59999fb6d9a228d21957f8b738d11dc87ddf4cb3e8aa9d26d8b75076abf77d58",
    "wave85/review/council/PROVENANCE.md": "c0b2464f7eeb4e31796ca68f8358e69fa264108e8340ac6b1ae75f689c1bc5d2",
    "wave85/review/council/RENDER.md": "b6c78c91cbe242d3d12bf2bbdbf38dedeb308071edf016bb7aa119591073fb01",
    "wave85/review/council/SCOPE_COUNCIL.md": "c2f2295d13584d1dff52f1ba9c7da208c862d9250588da5c748b7e7fa54660d0",
    "wave85/review/council/ap_peer.json": "4cec36b628c23c5cb7f5d498d06120cae8d9126c155f8d81df16bff83b7b8c2c",
    "wave85/review/council/ap_peer.py": "c0ef9d3a40c85b2c782a1df5eb8975d8b299aa80c5cafc0d9ec716afaf000c9a",
    "wave85/review/council/block_peer.json": "b5cd8f2a1ae81949a9fe7982b1ddf2af2010b21f53dda0d97611123b5b598911",
    "wave85/review/council/block_peer.py": "e1133c43f3ef5023759b7fb305bf05792c0d7dba0092adfafd3f703643c11763",
    "wave85/review/council/block_peer_gcd.tsv": "e768460941b2a95abbe3391a067408e620fbbd9f87fb6778343fe0f88007c9f9",
    "wave85/review/council/block_peer_inventory.tsv": "d77ecce4c60329713107e4371128b9e74cc397b5e13239d8417e6ee7eab288d5",
    "wave85/review/council/block_peer_sieve.cpp": "e8c18d9334a91b422845587bd33dc5b8a4e66473b9dcbf299cd8327c9ce58915",
    "wave85/review/council/direction_peer.json": "e63f329f2a2178c10e228cddcdab9f3fdfb8cf2170bf61a7080252c79c69a00a",
    "wave85/review/council/direction_peer.py": "a22a48551e711763c7a3f019e5718a9b87c37a6a69f9e08ff0cbea3721f636e1",
    "wave85/review/council/extra_modular_gcd.tsv": "e768460941b2a95abbe3391a067408e620fbbd9f87fb6778343fe0f88007c9f9",
    "wave85/review/council/extra_peer.json": "644d9e2af94ac2e2e5a04366da657421eac50ff42bde03a1ce58dcb143e44da9",
    "wave85/review/council/extra_peer.py": "4f5e6e27fe5d1711471a68086b4fa416c97fe20326a1a12cdbae6ad09f187c18",
    "wave85/review/council/gate_peer.json": "10f4463e9bfb66ab306b5fa4a4afe8e6c4ea38ce4f86b8ba637607c508a533e2",
    "wave85/review/council/gate_peer.py": "17d5e6b55ef65c02fa56d7226413627ea8d9c1230d8cbc34336e3b14f584bfd4",
    "wave85/review/council/promotion_modular_gcd.cpp": "6eede8cd7ef43fb6df434fb088469130e77ffe44421cbb8ee9619477bea6ad92",
    "wave85/review/council/promotion_modular_gcd.tsv": "d1fe5b35da4852ef900ab96a599898b400f637717ad842a2b79c6e0e7ccf814d",
    "wave85/review/council/promotion_peer.json": "0da8c10132e106207e9c08a478f0fe7278e4ef32a1e2177365873c129831d4ff",
    "wave85/review/council/promotion_peer.py": "5e81a4713c30eb2a8ee9be2167eca45dcb9c47ef90f57aee162d618fdb43f982",
    "wave85/review/council/provenance_peer.json": "c6aa94f6c14a79a497e86af95fbc5bf7c1c317817f60e905d8e158517902cf3b",
    "wave85/review/council/provenance_peer.py": "fa70c3b2da178c1320cc5846ac920878124a2ab454333327df7ff7be5bbab265",
    "wave85/review/gate/REVIEW.md": "5ea88d619c3940d30866f107c5afda94d5347b274344cc8fcd0b17c5201b6e30",
    "wave85/review/gate/check_pins.py": "2d8d5e5d12b91eebf722a6f3f0151c3d4c6df3ecc01ec624d130e72ed6decabd",
    "wave85/review/gate/check_semantics.py": "19005371b86d6e4c9903fe78ae08ba5397c5c52173acbe71a324772b0c0e52e8",
    "wave85/review/gate/pins.json": "482975bf2863a0e22b1948dc355e64ce8bbeef6049f6be46fc6886eee0965fbc",
    "wave85/review/gate/semantics_all.json": "0bd05cc6a12438d8f6d7eb39919e01f5718734da54cd2f000688c9a6e3c1844a",
    "wave85/review/gate/semantics_t03.json": "ab217ae1309ef6deb0039273e97d3053812029d24384c71aff665d6042c1e992",
    "wave85/review/ge100/REVIEW.md": "07d8328cbaa09a681cdb295c45966d142b02a051759979f8070d7bdbef4b6cd1",
    "wave85/review/ge100/direct_gcd.cpp": "defff6d38a68ad2d7b2c71baa0250a1fd2e29c2df3865a5264015eea6fd4a08f",
    "wave85/review/ge100/direct_gcd.tsv": "f4d13b41d3211fa794764f09fdd9889e2cdbfd310256379f199dd5062822a582",
    "wave85/review/ge100/independent.json": "583d24a82b1500aae0e63f3f57dced7710e867d079410e357e56ae7884887a36",
    "wave85/review/ge100/verify_direct.py": "48ae7f010c1bc0a7f901560f962319ce1d7db6f394808942788ce444fed65556",
    "wave85/review/integer/REVIEW.md": "abb56ed557e17b922e0b7491ed25ae75a80351e93d33d7f66c93241c26dcbd07",
    "wave85/review/integer/direction_scan.json": "66af91421759cef83fcb29573421f265b64a99204ca92675409bc731f4529395",
    "wave85/review/integer/full_gcd.txt": "7265fe823f7b4ae0422f2bad31da08624d9ce339ec2196d3f75e9a318bdd64e0",
    "wave85/review/integer/independent.json": "13d9fb5f16542ad9da544f94c41872d5fa61b0fb37b898d0a68fa8594f8e1a6b",
    "wave85/review/integer/scan_direction_bounds.py": "93208c93ee519f0c10c57ad52e019715b281e39f77223d7e24f336d812279167",
    "wave85/review/integer/verify_integer_peer.py": "b14c02db9d29d4ee4786cc409fd66b22238bcd4755738a7047996b838607e43f",
    "wave85/review/live/w85_t01_live.json": "5c6d0a6b68a4a87ff40a538f1b2d7dd88afcd200484e3c258fb9a6c2391db897",
    "wave85/review/live/w85_t02_live.json": "20410b09e2a7fdf1b848db33c8a51368b0768bfdbad75feb16df1e6cce24d26c",
    "wave85/review/live/w85_t03_live.json": "e233e9037179eef134faf11d96091090945d4c15830eaac4e415590c01d32313",
    "wave85/review/live/w85_t04_live.json": "7673bc7977b55cb0fef729ad84b5ca01200ee6f36c2861f8d2f9dd051ee0c58a",
    "wave85/review/live/w85_t05_live.json": "2039fdccad09838e44280d0c32ae24d1b411e001bc9bf2dd4731c6078b602f5f",
    "wave85/review/live/w85_t06_live.json": "e1376a7436ea6652fb3861f51f6df91672c003cd22710c43d4661707a17498e3",
    "wave85/review/live/w85_t07_live.json": "f9c5d86bdc4aab556d1a931171cafd3a40674c0d535d47b37486f4bf7ba8ef6e",
    "wave85/review/live/w85_t08_live.json": "dcf8ae7bef2b11f87283f141b7edc1b94e9d1c8a4c90148da6258f8a0e8e0507",
    "wave85/review/live/w85_t09_live.json": "30ff46bd340c5d0fd77a164dde75156373664dcfed9c24d0141191721c7ae48a",
    "wave85/review/preflight.log": "f87aacc53592e417c55654201e074689152a338893bb175c084a473873f3ae63",
    "wave85/review/promoted/REVIEW.md": "cdf50726c4817a675bab31e6473c6d2ef6a2cd5de9b9da9844c44a0012a3408b",
    "wave85/review/promoted/direct_gcd.cpp": "defff6d38a68ad2d7b2c71baa0250a1fd2e29c2df3865a5264015eea6fd4a08f",
    "wave85/review/promoted/direct_gcd.tsv": "d1fe5b35da4852ef900ab96a599898b400f637717ad842a2b79c6e0e7ccf814d",
    "wave85/review/promoted/independent.json": "fd65105e45a5f53df3e66c21961187343698b93e61eb2e0387e73cd8ef56ab7a",
    "wave85/review/promoted/t02_selected_witnesses.json": "3a0dc743943b6d9d73a49a8536cc56126f04eed6d3d994d2533496024346a083",
    "wave85/review/promoted/verify_block_promotions.py": "f8ebbe0ffa4f5e7d7b256fd6f05cab4e6602bfa893ff81143e346552b6b0003f",
    "wave85/review/roots/REVIEW.md": "2a351931af68bc941b2ee36056b3a873394de8a5e6e3e641e043ec33e34170a0",
    "wave85/review/roots/direct_rank.json": "32f67ce5936af7ee1e2dd672aa1bb6b6192c37e9c008341293d7b3c1fa8ac57a",
    "wave85/review/roots/peer.json": "e0724816b0ad0c0e52e6a62bc4c843a5dba163cc0db6f1dcf322b3fafe88b265",
    "wave85/review/roots/peer.py": "728587c63fb75426c9601ccfe2082019b599ffcb4d8cf93808fdc4febacca3be",
    "wave85/review/unified.log": "678881b3424842a3b2bbaefe5f8d6105daad76de497f0e5ce9106b8e1fc49ddb",
    "wave85/review/unified_replay.json": "e69e72b38f8ee79b4f66970ac0a0042e61ad41e16ef9b6e7e475600b292e697e",
    "wave85/source/W85_SYNTHESIS_AND_PROOFS.md": "fcbdf7d94287a1f2dec131fc8c62db9799379787ad605ead4eabda7c5d56a0b4",
    "wave85/source/WAVES_48_TO_85_DELTA_LEDGER.json": "d1387c503c860e6956d645c3899a5cd11775a622482536370277294767f34676",
    "wave85/source/external_preflight_w85.py": "af4db6834ff7cbf20543b3e61df5cd5e17dcda2c549e9004b8880498ca8a2d1b",
    "wave85/source/run_w85_unified_gate.py": "5f4fb3378a2927a4c1eebec29ea379165323178d1722bb1ae2f331012b739966",
    "wave85/source/w85_gate_validator.py": "486cba769c5fd8496a7a16ee08d6b445548a060c66ddfe9240ad6cde68b706f0",
    "wave85/source/w85_pins_cache.json": "f22cd5d63785985fcdb4400a6008b482c81e308078e59c57035fbb34b14dc6be",
    "wave85/source/w85_t01_ge100_batch10_r21_30.py": "d61854f89334b9ef57c7b32c58038d55be2e99e071211f02dad47c975acd26a0",
    "wave85/source/w85_t02_expanded_overlap_and_blocks.py": "54baa5f7af3c20b85509f0da4a7f375f9afade2d3db977f60b1c05f7aa9becd2",
    "wave85/source/w85_t03_mixed_fiber_and_integer_offset_pilot.py": "10df666bdb044a7f691d8bc82a4f7e968a3efbbd4516c4518af116450fd9603d",
    "wave85/source/w85_t04_delayed_tilt_ap_and_regressions.py": "8a1f8911d52af474f3a0b756612919a5f7c6bd351886440a17a33afcd30fb5db",
    "wave85/source/w85_t05_roots_74_4_0_and_canonical.py": "5d1c2d06d41e737860dca29b5f7a97879edbaba20ec99af19b4106e9c142c5ff",
    "wave85/source/w85_t06_provenance_and_w84_manifests.py": "74ba675c59ed4d15fc7bff224551833676d1da5bfd27d23979aff1736a6075bf",
    "wave85/source/w85_t07_certs_schema_and_governance.py": "0c46758621cece2c48f1772606b40d864cf898282b7e948f0e173a373cd29e62",
    "wave85/source/w85_t08_gate_selftest.py": "5c5ac5accfa6c4efba0c7a8514eb18ed4dfaf347457d10a2eb2f4d17b86ccbfa",
    "wave85/source/w85_t09_cross_track_reconciler.py": "7a982f790bd29f858cdacad77958c8a4c2ff6f16e14c0b0661a3bdd364f35951",
}


def _sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def _check_ast_and_eol(name, raw_bytes):
    errs = []
    if raw_bytes.count(b"\r\n") > 0:
        errs.append(name + ": CRLF detected")
    if raw_bytes.replace(b"\r\n", b"").count(b"\r") > 0:
        errs.append(name + ": bare CR detected")
    tree = ast.parse(raw_bytes.decode("utf-8"), filename=name)
    for node in ast.walk(tree):
        if isinstance(node, ast.Constant) and isinstance(node.value, float):
            errs.append(name + ": float literal detected")
            break
        if isinstance(node, ast.Assert):
            errs.append(name + ": ast.Assert detected")
            break
        if isinstance(node, ast.Div):
            errs.append(name + ": ast.Div detected")
            break
    return errs


def verify_archive(zip_path):
    errs = []
    if not os.path.isfile(zip_path):
        return ["zip missing: " + zip_path]
    with zipfile.ZipFile(zip_path, "r") as zf:
        names = zf.namelist()
        if len(names) != len(set(names)):
            errs.append("duplicate zip entries")
        for n in names:
            if n.startswith("/") or ".." in n.split("/"):
                errs.append("unsafe path: " + n)
            if "\\" in n:
                errs.append("backslash path: " + n)
            if "__pycache__" in n or n.endswith(".pyc") or n.endswith(".pyo"):
                errs.append("bytecode artifact: " + n)
            if "688" in n.lower() and "queue" in n.lower():
                errs.append("private queue filename: " + n)
            zi = zf.getinfo(n)
            if zi.compress_type != zipfile.ZIP_DEFLATED:
                errs.append("uncompressed entry: " + n)
            if zi.file_size > 20000000:
                errs.append("oversized entry: " + n)
            if zi.file_size == 0:
                errs.append("empty entry: " + n)
        if set(names) != set(REQUIRED_ENTRIES):
            errs.append("entry set mismatch: missing=" + str(sorted(set(REQUIRED_ENTRIES) - set(names))) + " extra=" + str(sorted(set(names) - set(REQUIRED_ENTRIES))))
        for n in names:
            if n not in set(REQUIRED_ENTRIES):
                continue
            raw = zf.read(n)
            if n.endswith(".py"):
                try:
                    errs.extend(_check_ast_and_eol(n, raw))
                except Exception as exc:
                    errs.append(n + ": parse error " + str(exc))
            elif n.endswith(".json"):
                try:
                    obj = json.loads(raw.decode("utf-8"))
                    if n == "WAVES_48_TO_86_DELTA_LEDGER.json":
                        if obj.get("gate_label") != EXPECTED_GATE_LABEL:
                            errs.append("delta ledger bad gate_label")
                        if "RELEASE" in str(obj.get("gate_label", "")):
                            errs.append("delta ledger RELEASE label forbidden")
                        if obj.get("repo_head") != EXPECTED_REPO_HEAD:
                            errs.append("delta ledger bad repo_head")
                        gov = obj.get("governance", {})
                        if gov.get("pr_2") != "HOLD" or gov.get("issue_3") != "OPEN" or gov.get("issue_4") != "OPEN":
                            errs.append("delta ledger bad governance")
                    elif n == "w86_pins_cache.json":
                        pm = obj.get("pins", obj)
                        if len(pm) != 970:
                            errs.append("pins cache count != 970")
                except Exception as exc:
                    errs.append(n + ": json error " + str(exc))
            elif n.endswith(".md"):
                txt = raw.decode("utf-8")
                if raw.count(b"\r\n") > 0:
                    errs.append(n + ": CRLF detected")
                if EXPECTED_REPO_HEAD not in txt:
                    errs.append(n + ": missing repo head")
    return errs


def verify_repo_pins(repo_path):
    errs = []
    proc = subprocess.run(["git", "-C", repo_path, "rev-parse", "HEAD"], capture_output=True, text=True, check=False)
    head = proc.stdout.strip()
    if head != EXPECTED_REPO_HEAD:
        errs.append("repo HEAD mismatch: " + head)
    if len(TRANSITIVE_PINS) != 970:
        errs.append("embedded pin count != 970")
    ok = 0
    for rel, expected_sha in sorted(TRANSITIVE_PINS.items()):
        fp = os.path.join(repo_path, BASE_REL, rel)
        if not os.path.isfile(fp):
            errs.append("missing pin file: " + rel)
            continue
        if _sha256_file(fp) != expected_sha:
            errs.append("sha256 mismatch: " + rel)
            continue
        ok = ok + 1
    return ok, errs


def _write_mutated_zip(src_zip, dst_zip, mode):
    with zipfile.ZipFile(src_zip, "r") as zin, zipfile.ZipFile(dst_zip, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=9) as zout:
        infos = zin.infolist()
        for zi in infos:
            data = zin.read(zi.filename)
            name = zi.filename
            ctype = zipfile.ZIP_DEFLATED
            if mode == "drop_entry" and name == "W86_SYNTHESIS_AND_PROOFS.md":
                continue
            if mode == "extra_entry" and name == "W86_SYNTHESIS_AND_PROOFS.md":
                zout.writestr("unexpected_extra.txt", b"extra")
            if mode == "dup_entry" and name == "W86_SYNTHESIS_AND_PROOFS.md":
                zout.writestr(name, data)
            if mode == "pycache_entry" and name == "W86_SYNTHESIS_AND_PROOFS.md":
                zout.writestr("__pycache__/foo.pyc", b"abc")
            if mode == "traversal_entry" and name == "W86_SYNTHESIS_AND_PROOFS.md":
                zout.writestr("../escape.txt", b"abc")
            if mode == "abs_entry" and name == "W86_SYNTHESIS_AND_PROOFS.md":
                zout.writestr("/etc/evil.txt", b"abc")
            if mode == "backslash_entry" and name == "W86_SYNTHESIS_AND_PROOFS.md":
                zout.writestr("dir\\evil.txt", b"abc")
            if mode == "private_queue_entry" and name == "W86_SYNTHESIS_AND_PROOFS.md":
                zout.writestr("w62_688_queue.txt", b"secret")
            if mode == "uncompressed_entry" and name == "W86_SYNTHESIS_AND_PROOFS.md":
                ctype = zipfile.ZIP_STORED
            if mode == "empty_entry" and name == "W86_SYNTHESIS_AND_PROOFS.md":
                data = b""
            if mode == "crlf_py" and name == "w86_gate_validator.py":
                data = data.replace(b"\n", b"\r\n")
            if mode == "float_py" and name == "w86_gate_validator.py":
                data = data + b"\n_BAD_FLOAT = 1.5\n"
            if mode == "assert_py" and name == "w86_gate_validator.py":
                data = data + b"\ndef _bad():\n    assert True\n"
            if mode == "div_py" and name == "w86_gate_validator.py":
                data = data + b"\ndef _bad(a, b):\n    return a / b\n"
            if mode == "release_label_json" and name == "WAVES_48_TO_86_DELTA_LEDGER.json":
                obj = json.loads(data.decode("utf-8"))
                obj["gate_label"] = "W86_RELEASE_GATE"
                data = json.dumps(obj).encode("utf-8")
            if mode == "bad_gov_json" and name == "WAVES_48_TO_86_DELTA_LEDGER.json":
                obj = json.loads(data.decode("utf-8"))
                obj["governance"]["pr_2"] = "MERGED"
                data = json.dumps(obj).encode("utf-8")
            if mode == "bad_pins_count" and name == "w86_pins_cache.json":
                obj = json.loads(data.decode("utf-8"))
                pm = obj.get("pins", obj)
                first_k = next(iter(pm.keys()))
                del pm[first_k]
                data = json.dumps(obj).encode("utf-8")
            new_zi = zipfile.ZipInfo(name)
            new_zi.compress_type = ctype
            zout.writestr(new_zi, data)


def run_negative_tests(zip_path):
    modes = (
        "drop_entry",
        "extra_entry",
        "dup_entry",
        "pycache_entry",
        "traversal_entry",
        "abs_entry",
        "backslash_entry",
        "private_queue_entry",
        "uncompressed_entry",
        "empty_entry",
        "crlf_py",
        "float_py",
        "assert_py",
        "div_py",
        "release_label_json",
        "bad_gov_json",
        "bad_pins_count",
    )
    passed = 0
    failed = []
    td = tempfile.mkdtemp(prefix="w86_neg_")
    try:
        for m in modes:
            mz = os.path.join(td, m + ".zip")
            _write_mutated_zip(zip_path, mz, m)
            errs = verify_archive(mz)
            if len(errs) > 0:
                passed = passed + 1
            else:
                failed.append(m)
    finally:
        shutil.rmtree(td, ignore_errors=True)
    return passed, len(modes), failed


def dispatch_gate(zip_path, repo_path, timeout_s, workers):
    td = tempfile.mkdtemp(prefix="w86_dispatch_")
    try:
        with zipfile.ZipFile(zip_path, "r") as zf:
            zf.extractall(td)
        out_dir = os.path.join(td, "out")
        out_json = os.path.join(td, "unified_gate.json")
        cmd = [
            sys.executable,
            "-B",
            "-O",
            os.path.join(td, "run_w86_unified_gate.py"),
            "--repo",
            repo_path,
            "--src-dir",
            td,
            "--out-dir",
            out_dir,
            "--out",
            out_json,
            "--workers",
            str(workers),
            "--timeout",
            str(timeout_s),
        ]
        proc = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout_s + 120, check=False)
        gate_doc = None
        if os.path.isfile(out_json):
            with open(out_json, "r", encoding="utf-8") as fh:
                gate_doc = json.load(fh)
        if proc.returncode != 0:
            sys.stderr.write("DISPATCH FAILED rc=" + str(proc.returncode) + "\n")
            if proc.stdout:
                sys.stderr.write("STDOUT:\n" + proc.stdout[-4000:] + "\n")
            if proc.stderr:
                sys.stderr.write("STDERR:\n" + proc.stderr[-4000:] + "\n")
            return False, gate_doc
        return True, gate_doc
    finally:
        shutil.rmtree(td, ignore_errors=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--zip", required=True)
    ap.add_argument("--repo", required=True)
    ap.add_argument("--run-neg-tests", action="store_true")
    ap.add_argument("--dispatch-gate", action="store_true")
    ap.add_argument("--timeout", type=int, default=600)
    ap.add_argument("--workers", type=int, default=3)
    args = ap.parse_args()

    arch_errs = verify_archive(args.zip)
    if arch_errs:
        sys.stderr.write("ARCHIVE FAIL: " + str(arch_errs) + "\n")
        return 1
    sys.stdout.write("ARCHIVE OK: 15/15 entries, AST 0/0/0, compressed\n")

    pins_ok, pin_errs = verify_repo_pins(args.repo)
    if pin_errs:
        sys.stderr.write("PINS FAIL: " + str(pin_errs[:10]) + "\n")
        return 1
    sys.stdout.write("PINS OK: " + str(pins_ok) + "/970 verified at " + EXPECTED_REPO_HEAD + "\n")

    if args.run_neg_tests:
        p, tot, fail = run_negative_tests(args.zip)
        if fail:
            sys.stderr.write("NEG TESTS FAIL: " + str(fail) + "\n")
            return 1
        sys.stdout.write("NEG TESTS OK: " + str(p) + "/" + str(tot) + " rejected\n")

    if args.dispatch_gate:
        ok, gdoc = dispatch_gate(args.zip, args.repo, args.timeout, args.workers)
        if not ok:
            return 1
        sys.stdout.write(
            "DISPATCH OK: " + str(gdoc.get("tracks_passed")) + "/" + str(gdoc.get("tracks_total"))
            + " tracks, elapsed=" + str(gdoc.get("elapsed_ms")) + "ms\n"
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
