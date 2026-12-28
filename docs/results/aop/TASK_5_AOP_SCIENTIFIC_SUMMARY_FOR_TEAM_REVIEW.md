# Task 5 — AOP Integration Scientific Summary for Research-Team Review

**Status:** Implemented and validated **offline / disabled by default** for Milestone 2 readiness. **Milestone 1 pipeline, 26-dataset baseline, 28-dataset candidate cohort, and 113 provisional chemical classifications remain completely unchanged.**

- **Controls Verified:** `ENABLE_AOP_INTEGRATION = False`, `ENABLE_AOP_FEATURES_FOR_TRAINING = False`, `ENABLE_AOP_UI = False`.
- **Curated AOP Database:** 14 DNT/neurotoxicity AOPs from OECD AOP-Wiki (`8` OECD WPHA/WNT-endorsed, `6` under development), covering all 12 prioritized developing human nervous system processes across 131 deduplicated MIE/KE/AO mappings.
- **Leakage & Circularity Prevention:** DNT labels, chemical names, and known chemical-to-AOP stressor links are strictly blocked from feature matrices (`assert_no_aop_leakage`); cohort-overlapping study PMIDs are flagged; scaling is restricted to `TRAIN` partitions only.
- **Next Action:** Remains inactive until Dr. Lee and Dr. Pranav approve Milestone 1 completion and authorize Milestone 2 comparative evaluation (Models A–D).
