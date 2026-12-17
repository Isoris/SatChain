"""n_series.inventory: canonical E-element inventory, one module per product: copies (E_copies, E_variants), entries (E_entries),
chains (E_chains, E_chain_links), opportunities (E_runs, E_loci, eligible_opportunities_*), checks (CHECKS, STATE_COUNTS); io = readers
bound to satutils. Ported 2026-12-17 from the lane WL139 WL01 package `einv` (the products are identical in content to the lane build;
tests/test_n_series.py and claim C46). Functions take paths or rows as arguments; the CLI is ../n00_inventory.py (stage n00_inventory)."""
