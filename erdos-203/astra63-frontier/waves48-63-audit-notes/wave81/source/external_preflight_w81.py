#!/usr/bin/env python3
"""Wave 81 External Preflight Verifier (450/450 pins, 17/17 neg tests, full nested outer-dispatch validation)."""
from __future__ import annotations

import argparse
import ast
import hashlib
import importlib.util
import json
import os
import subprocess
import sys
import tempfile
import zipfile
from pathlib import Path

EXPECTED_HEAD = "d8b90c1ecadac036fc0fdc9e2e0626ac85fd5b8e"
DEFAULT_BRANCH_HEAD = "b4437020f3761252f5f7538008176fa3496f2009"
TRANSITIVE_PINS: dict[str, str] = {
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
    "wave80/review/q17/live_t05.json": "2547722dbbca661576a6c40049d091b3ba357e77ded89d8c271e529dda4e366f"
}

REQUIRED_ZIP_ENTRIES = (
    "SHA256SUMS.txt",
    "W81_SYNTHESIS_AND_PROOFS.md",
    "WAVES_48_TO_81_DELTA_LEDGER.json",
    "external_preflight_w81.py",
    "run_w81_unified_gate.py",
    "w81_gate_validator.py",
    "w81_t01_w4_56strata_exact_resultant_closure.py",
    "w81_t02_w4_7strata_and_w5w6_attack.py",
    "w81_t03_patched_v2zero_v3nonzero_closure.py",
    "w81_t04_m2_cubic_77bit_and_kernel_scope.py",
    "w81_t05_ap_2040_and_q17_audit.py",
    "w81_t06_m6_w64_1412_and_audit.py",
    "w81_t07_s19_exact_and_provenance.py",
    "w81_t08_gate_selftest.py",
    "w81_t09_scope_certs_and_w80_manifest.py",
)


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def ast_counts(text: str, name: str) -> tuple[int, int, int]:
    tree = ast.parse(text, filename=name)
    floats = 0
    asserts = 0
    divs = 0
    for node in ast.walk(tree):
        if isinstance(node, ast.Constant) and isinstance(node.value, float):
            floats += 1
        elif isinstance(node, ast.Assert):
            asserts += 1
        elif isinstance(node, ast.Div):
            divs += 1
    return floats, asserts, divs


def verify_repo(repo_dir: Path) -> list[str]:
    errs: list[str] = []
    if not repo_dir.is_dir():
        return [f"repo dir missing: {repo_dir}"]
    head_proc = subprocess.run(
        ["git", "-C", str(repo_dir), "rev-parse", "HEAD"],
        capture_output=True,
        text=True,
    )
    if head_proc.returncode != 0 or head_proc.stdout.strip() != EXPECTED_HEAD:
        errs.append(f"repo HEAD mismatch: {head_proc.stdout.strip()} != {EXPECTED_HEAD}")
    st_proc = subprocess.run(
        ["git", "-C", str(repo_dir), "status", "--porcelain"],
        capture_output=True,
        text=True,
    )
    if st_proc.returncode != 0 or st_proc.stdout.strip():
        errs.append("repo worktree is dirty")
    notes_root = repo_dir.joinpath("erdos-203", "astra63-frontier", "waves48-63-audit-notes")
    for rel, expected_sha in TRANSITIVE_PINS.items():
        fp = notes_root.joinpath(rel)
        if not fp.is_file():
            errs.append(f"missing pinned file: {rel}")
            continue
        raw = fp.read_bytes()
        if sha256_bytes(raw) != expected_sha:
            errs.append(f"sha256 mismatch on {rel}")
        if b"\r" in raw:
            errs.append(f"CR/CRLF byte in pinned file {rel}")
    for p in repo_dir.rglob("*.pyc"):
        errs.append(f"bytecode artifact in repo: {p}")
    return errs


def verify_zip_archive(zip_path: Path) -> list[str]:
    errs: list[str] = []
    if not zip_path.is_file():
        return [f"zip missing: {zip_path}"]
    try:
        zf = zipfile.ZipFile(zip_path, "r")
    except Exception as exc:
        return [f"invalid zip: {exc}"]
    with zf:
        infos = zf.infolist()
        names = [info.filename for info in infos]
        if len(names) != len(set(names)):
            errs.append("duplicate zip entries")
        for info in infos:
            nm = info.filename
            if nm.startswith("/") or ".." in Path(nm).parts:
                errs.append(f"unsafe zip path: {nm}")
            if nm.endswith(".pyc") or "__pycache__" in nm:
                errs.append(f"bytecode entry in zip: {nm}")
            if info.is_dir():
                errs.append(f"unexpected directory entry: {nm}")
            if (info.external_attr >> 16) & 0o170000 == 0o120000:
                errs.append(f"symlink entry in zip: {nm}")
        if sorted(names) != sorted(REQUIRED_ZIP_ENTRIES):
            errs.append("zip entry set does not match REQUIRED_ZIP_ENTRIES")
        if "SHA256SUMS.txt" not in names:
            errs.append("missing SHA256SUMS.txt")
            return errs
        sums_raw = zf.read("SHA256SUMS.txt")
        if b"\r" in sums_raw:
            errs.append("CR/CRLF in SHA256SUMS.txt")
        parsed_sums: dict[str, str] = {}
        for line in sums_raw.decode("utf-8").splitlines():
            if not line.strip():
                continue
            parts = line.split("  ", 1)
            if len(parts) != 2:
                errs.append(f"malformed SHA256SUMS line: {line}")
                continue
            digest, fname = parts
            if fname in parsed_sums:
                errs.append(f"duplicate SHA256SUMS entry: {fname}")
            parsed_sums[fname] = digest
        non_manifest = sorted(n for n in names if n != "SHA256SUMS.txt")
        if sorted(parsed_sums.keys()) != non_manifest:
            errs.append("SHA256SUMS.txt is not bijective with archive entries")
        for fname in non_manifest:
            raw = zf.read(fname)
            if b"\r" in raw:
                errs.append(f"CR/CRLF in {fname}")
            if parsed_sums.get(fname) != sha256_bytes(raw):
                errs.append(f"SHA256 mismatch in archive for {fname}")
            if fname.endswith(".py"):
                try:
                    f_cnt, a_cnt, d_cnt = ast_counts(raw.decode("utf-8"), fname)
                except Exception as exc:
                    errs.append(f"AST parse error in {fname}: {exc}")
                    continue
                if f_cnt or a_cnt or d_cnt:
                    errs.append(f"AST violation in {fname}: {f_cnt}/{a_cnt}/{d_cnt}")
    return errs


def run_negative_tests(zip_path: Path) -> tuple[int, int, list[str]]:
    base_entries: dict[str, bytes] = {}
    with zipfile.ZipFile(zip_path, "r") as zf:
        for info in zf.infolist():
            base_entries[info.filename] = zf.read(info.filename)

    def make_zip(tmp_dir: Path, name: str, entries: list[tuple[str, bytes, int]]) -> Path:
        out = tmp_dir.joinpath(name)
        with zipfile.ZipFile(out, "w", compression=zipfile.ZIP_DEFLATED) as zout:
            for ename, data, mode in entries:
                zi = zipfile.ZipInfo(ename, date_time=(2026, 12, 29, 0, 0, 0))
                zi.external_attr = (mode & 0xFFFF) << 16
                zout.writestr(zi, data)
        return out

    def rebuild_sums(ed: dict[str, bytes]) -> bytes:
        lines = []
        for k in sorted(ed.keys()):
            if k == "SHA256SUMS.txt":
                continue
            lines.append(f"{sha256_bytes(ed[k])}  {k}")
        return ("\n".join(lines) + "\n").encode("utf-8")

    cases: list[tuple[str, list[tuple[str, bytes, int]]]] = []
    c1 = {k: v for k, v in base_entries.items() if k != "SHA256SUMS.txt"}
    cases.append(("missing_sha256sums", [(k, v, 0o100644) for k, v in c1.items()]))
    c2 = dict(base_entries)
    c2["W81_SYNTHESIS_AND_PROOFS.md"] = c2["W81_SYNTHESIS_AND_PROOFS.md"] + b"\ntamper\n"
    cases.append(("tampered_content", [(k, v, 0o100644) for k, v in c2.items()]))
    c3 = dict(base_entries)
    c3["extra.txt"] = b"extra\n"
    cases.append(("extra_unmanifested_file", [(k, v, 0o100644) for k, v in c3.items()]))
    c4 = {k: v for k, v in base_entries.items() if k != "w81_t01_w4_56strata_exact_resultant_closure.py"}
    c4["SHA256SUMS.txt"] = rebuild_sums(c4)
    cases.append(("missing_required_script", [(k, v, 0o100644) for k, v in c4.items()]))
    c5 = dict(base_entries)
    c5["w81_t01_w4_56strata_exact_resultant_closure.py"] = c5["w81_t01_w4_56strata_exact_resultant_closure.py"].replace(b"\n", b"\r\n", 1)
    c5["SHA256SUMS.txt"] = rebuild_sums(c5)
    cases.append(("crlf_in_py", [(k, v, 0o100644) for k, v in c5.items()]))
    c6 = dict(base_entries)
    c6["W81_SYNTHESIS_AND_PROOFS.md"] = c6["W81_SYNTHESIS_AND_PROOFS.md"] + b"\r"
    c6["SHA256SUMS.txt"] = rebuild_sums(c6)
    cases.append(("bare_cr_in_md", [(k, v, 0o100644) for k, v in c6.items()]))
    c7 = dict(base_entries)
    c7["w81_t01_w4_56strata_exact_resultant_closure.py"] = c7["w81_t01_w4_56strata_exact_resultant_closure.py"] + b"\n_BAD_FLOAT = 1.5\n"
    c7["SHA256SUMS.txt"] = rebuild_sums(c7)
    cases.append(("ast_float_literal", [(k, v, 0o100644) for k, v in c7.items()]))
    c8 = dict(base_entries)
    c8["w81_t01_w4_56strata_exact_resultant_closure.py"] = c8["w81_t01_w4_56strata_exact_resultant_closure.py"] + b"\nassert True\n"
    c8["SHA256SUMS.txt"] = rebuild_sums(c8)
    cases.append(("ast_assert_stmt", [(k, v, 0o100644) for k, v in c8.items()]))
    c9 = dict(base_entries)
    c9["w81_t01_w4_56strata_exact_resultant_closure.py"] = c9["w81_t01_w4_56strata_exact_resultant_closure.py"] + b"\n_BAD_DIV = 3 / 2\n"
    c9["SHA256SUMS.txt"] = rebuild_sums(c9)
    cases.append(("ast_div_op", [(k, v, 0o100644) for k, v in c9.items()]))
    c10 = dict(base_entries)
    c10["bad.pyc"] = b"pyc"
    c10["SHA256SUMS.txt"] = rebuild_sums(c10)
    cases.append(("bytecode_pyc", [(k, v, 0o100644) for k, v in c10.items()]))
    c11 = dict(base_entries)
    c11["../escape.txt"] = b"escape\n"
    cases.append(("path_traversal", [(k, v, 0o100644) for k, v in c11.items()]))
    c12 = dict(base_entries)
    c12["/abs.txt"] = b"abs\n"
    cases.append(("absolute_path", [(k, v, 0o100644) for k, v in c12.items()]))
    c13 = [(k, v, 0o120777 if k == "W81_SYNTHESIS_AND_PROOFS.md" else 0o100644) for k, v in base_entries.items()]
    cases.append(("symlink_entry", c13))
    c14 = [(k, v, 0o100644) for k, v in base_entries.items()]
    c14.append(("W81_SYNTHESIS_AND_PROOFS.md", base_entries["W81_SYNTHESIS_AND_PROOFS.md"], 0o100644))
    cases.append(("duplicate_entry", c14))
    c15 = dict(base_entries)
    c15["SHA256SUMS.txt"] = c15["SHA256SUMS.txt"] + b"MALFORMED_LINE\n"
    cases.append(("malformed_sha256sums", [(k, v, 0o100644) for k, v in c15.items()]))
    c16 = [(k, v, 0o100644) for k, v in base_entries.items()]
    c16.append(("subdir/", b"", 0o040755))
    cases.append(("directory_entry", c16))
    c17 = dict(base_entries)
    c17["w81_t01_w4_56strata_exact_resultant_closure.py"] = b"def broken(:\n"
    c17["SHA256SUMS.txt"] = rebuild_sums(c17)
    cases.append(("syntax_error_py", [(k, v, 0o100644) for k, v in c17.items()]))

    rejected = 0
    failures: list[str] = []
    with tempfile.TemporaryDirectory(prefix="w81_neg_") as td:
        td_path = Path(td)
        for cname, entries in cases:
            zp = make_zip(td_path, f"{cname}.zip", entries)
            errs = verify_zip_archive(zp)
            if errs:
                rejected += 1
            else:
                failures.append(f"neg test NOT rejected: {cname}")
    return rejected, len(cases), failures


def main() -> int:
    parser = argparse.ArgumentParser(description="Wave 81 External Preflight Verifier")
    parser.add_argument("--zip", required=True, dest="zip_path")
    parser.add_argument("--repo", default=os.environ.get("ERDOS_REPO_DIR", "/tmp/repo_w80"))
    parser.add_argument("--run-neg-tests", action="store_true")
    parser.add_argument("--dispatch-gate", action="store_true")
    args = parser.parse_args()

    zip_path = Path(args.zip_path).resolve()
    repo_dir = Path(args.repo).resolve()

    repo_errs = verify_repo(repo_dir)
    zip_errs = verify_zip_archive(zip_path)

    neg_rejected = 0
    neg_total = 0
    neg_failures: list[str] = []
    if args.run_neg_tests:
        neg_rejected, neg_total, neg_failures = run_negative_tests(zip_path)

    preflight_ok = not repo_errs and not zip_errs and not neg_failures
    unified_gate = None
    gate_errs: list[str] = []
    outer_validated = False

    if args.dispatch_gate and preflight_ok:
        with tempfile.TemporaryDirectory(prefix="w81_dispatch_") as td:
            td_path = Path(td)
            with zipfile.ZipFile(zip_path, "r") as zf:
                zf.extractall(td_path)
            gate_script = td_path.joinpath("run_w81_unified_gate.py")
            env = dict(os.environ)
            env["ERDOS_REPO_DIR"] = str(repo_dir)
            env["PYTHONDONTWRITEBYTECODE"] = "1"
            proc = subprocess.run(
                [sys.executable, "-B", "-O", str(gate_script), "--repo", str(repo_dir)],
                capture_output=True,
                text=True,
                env=env,
            )
            if proc.returncode != 0:
                gate_errs.append(f"unified gate exit {proc.returncode}: {proc.stderr.strip()[:400]}")
            lines = [ln for ln in proc.stdout.splitlines() if ln.strip()]
            if len(lines) != 1:
                gate_errs.append(f"unified gate stdout line count {len(lines)} != 1")
            else:
                try:
                    unified_gate = json.loads(lines[0])
                except Exception as exc:
                    gate_errs.append(f"unified gate JSON error: {exc}")

            outer_candidate = {
                "preflight": "PASS" if preflight_ok else "FAIL",
                "head": EXPECTED_HEAD,
                "default_branch_head": DEFAULT_BRANCH_HEAD,
                "pins_verified": len(TRANSITIVE_PINS) if not repo_errs else 0,
                "pins_total": len(TRANSITIVE_PINS),
                "zip_path": zip_path.name,
                "zip_sha256": sha256_bytes(zip_path.read_bytes()) if zip_path.is_file() else "",
                "neg_tests": {"rejected": neg_rejected, "total": neg_total},
                "unified_gate": unified_gate,
            }

            val_path = td_path.joinpath("w81_gate_validator.py")
            spec = importlib.util.spec_from_file_location("w81_gate_validator_ext", str(val_path))
            if spec is None or spec.loader is None:
                gate_errs.append("unable to load w81_gate_validator.py from archive")
            else:
                gv = importlib.util.module_from_spec(spec)
                spec.loader.exec_module(gv)
                try:
                    gv.validate_outer_dispatch_result(
                        outer_candidate,
                        EXPECTED_HEAD,
                        len(TRANSITIVE_PINS),
                    )
                    outer_validated = True
                except gv.GateValidationError as exc:
                    gate_errs.append(f"outer_dispatch_validation_failed:{exc}")

    overall_pass = (
        preflight_ok
        and not gate_errs
        and (not args.dispatch_gate or (outer_validated and unified_gate is not None and unified_gate.get("status") == "PASS"))
    )

    outer_payload = {
        "preflight": "PASS" if preflight_ok else "FAIL",
        "overall_status": "PASS" if overall_pass else "FAIL",
        "head": EXPECTED_HEAD,
        "default_branch_head": DEFAULT_BRANCH_HEAD,
        "pins_verified": len(TRANSITIVE_PINS) if not repo_errs else 0,
        "pins_total": len(TRANSITIVE_PINS),
        "zip_path": zip_path.name,
        "zip_sha256": sha256_bytes(zip_path.read_bytes()) if zip_path.is_file() else "",
        "repo_errors": repo_errs,
        "zip_errors": zip_errs,
        "neg_tests": {"rejected": neg_rejected, "total": neg_total},
        "neg_test_failures": neg_failures,
        "gate_dispatched": bool(args.dispatch_gate),
        "outer_dispatch_validated": outer_validated,
        "gate_errors": gate_errs,
        "unified_gate": unified_gate,
    }

    print(json.dumps(outer_payload, sort_keys=True))
    return 0 if overall_pass else 1


if __name__ == "__main__":
    raise SystemExit(main())
