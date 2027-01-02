# Wave66 audit and correction

**HOLD.** See [review/VERDICT.md](review/VERDICT.md), especially its P0 local moment correction. The raw Wave66 ZIP SHA-256 is `0e8a89d2e75f87b51d03e29577ea6b769358b7d23d2186ebe5c7fef6410867f8`; 47 distinct entries, 46/46 manifest entries checked. The source directory preserves 46 text files (including the archive's manifest); it intentionally omits the 26,920-byte `01_issue4_live_and_primality/__pycache__/w66_issue4_live_audit_and_solver.cpython-311.opt-1.pyc`, SHA-256 `736aebb43926e2598035df609ff1a9ed9ce350bd363d44f9488e143a81cb6d81`. Thus the original manifest describes the supplied ZIP, not the reduced source tree. No bytecode was executed. Original notes are archival, not endorsements.

Derived independent evidence is under review/. Some finite checks require the previously supplied Wave64 archive (SHA-256 `8b97000002e34b8475c56a4f8cead1dfb3d6ae3211fdcb2614325e24b017c5a0`) and Wave65 source/audit from prior commits. Erdős #203 remains open.

The independent repo text manifest is [review/TEXT_SHA256SUMS.txt](review/TEXT_SHA256SUMS.txt); run sha256sum -c ../review/TEXT_SHA256SUMS.txt from source/.
