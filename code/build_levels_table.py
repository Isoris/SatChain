"""build_levels_table.py (2026-11-17): the key table of the classification, from the largest thing to the smallest (author: "this is
the key table; it should appear as a supplementary table; we will add to it little by little").
The MASTER is docs/levels/SatChain_levels.tsv (columns: scale, level, definition, example_name, threshold_or_method, status). Add or
edit rows there, in the order largest -> smallest, then run this script: it rebuilds the styled workbook
docs/levels/Supplementary_Table_SatChain_levels.xlsx with the house style. status = applied / first version / in progress / legacy /
reported (working column; drop it for submission with --no-status).
usage: build_levels_table.py [--no-status]"""
import sys, os, csv
R = (os.environ.get('SATCHAIN_ROOT') or os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); D = f'{R}/docs/levels'
rows = list(csv.reader(open(f'{D}/SatChain_levels.tsv', encoding='utf-8'), delimiter='\t')); head, rows = rows[0], rows[1:]
if '--no-status' in sys.argv: k = head.index('status'); head = head[:k] + head[k + 1:]; rows = [r[:k] + r[k + 1:] for r in rows]
sys.path.insert(0, r'F:\data\manuscript_ready\_style'); import house_xlsx_style as hx
wb = hx.new_workbook(); hx.add_table_sheet(wb, 'Levels', head, rows); hx.save(wb, f'{D}/Supplementary_Table_SatChain_levels.xlsx'); print(len(rows), 'rows')
