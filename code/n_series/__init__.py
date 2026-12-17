"""n_series (2026-12-17): the N-series stage group of SatChain (stage group "13 N-SERIES" of dag/stages.toml; "7 N-SERIES" in the WL139 plan).
One stage per N line (n01 ... n09) on top of the canonical E inventory (n00_inventory) and the joint Gar + Mac E library (e_joint_library).
  inventory/            canonical E-copy / entry / variant / run / locus / chain / opportunity registries (port of WL139 WL01)
  n00_inventory.py      CLI of the inventory (stage n00_inventory)
  e_joint_library.py    joint E entries over all genomes, crosswalk, copy counts per genome; E modules through xsp_library.py joint
  n06a_specificity.py   analytic specificity of every entry (stage n06a)
  n03_characterise.py   descriptive characterisation A-C and the sequence-similarity network layer L1 (stage n03)
  contract.py           the result-contract fields (07_RESULT_CONTRACT of the N-series spec v0.7) and the null contracts
  run_overlay.py        runs these stages from dag/stages.toml on a READ-ONLY run root, all outputs under an overlay root
Every stage reads --run and writes under --out. Descriptive stages make no inferential claim; a state is never more than COMPUTED here."""
