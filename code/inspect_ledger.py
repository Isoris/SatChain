"""inspect_ledger.py (plot inspection 2026-11-17): writes plot_inspection_2026-11-17/inspection_ledger.tsv from the notes taken while reading the plots.
One row per page / figure inspected. Tags are a controlled list (see TAGS). how = single (page read alone), sheet (contact sheet), not inspected."""
import csv, os
V = (os.environ.get('SATCHAIN_ROOT') or os.path.dirname(os.path.dirname(os.path.abspath(__file__)))).replace(os.sep, '/')   # v4.9 copy 2026-11-18: root = parent of code/ (was the v4.8 tree); O = V + '/plot_inspection_2026-11-17'
TAGS = dict(MULTI_PERIOD='unit is a multiple of a shorter period', PHASE='groups are phase states of one repeat', LENGTH_VARIANT='groups differ in unit length; inserted bases not drawn',
            EDGE_CLUSTER='linked positions packed at the start or end of the unit', WINDOW_CLUSTER='linked positions packed in one inner window', SHARP_BLOCKS='discrete haplotype blocks',
            STAIRCASE='nested blocks, positions switch one after another', ARRAY_PRIVATE='blocks follow the array bar', SHARED='same blocks in many arrays', UNLINKED='variable positions without blocks',
            NOISE_SHORT='short unit, stripes only', GAP_COLUMNS='gap columns drive the picture', BLOCKS_UNEXPLAINED='blocks not explained by subfamily / letter bars', FIXED_SPACER='recurrent spacer of constant length and order',
            SAT_PART_VARIES='satellite part between spacers irregular', RTE='RTE hit in the units', STRAND_SWITCH='strand switch inside the locus', TWO_FAMILY_UNIT='two satellite families alternate',
            CLASS_LOOKS_OTHER='class label does not match the look', GENE_ARRAY='gene array', NOT_CANDIDATE_BUT_LARGE='large array of the 03 family that is not the candidate centromere array',
            HALVES_DIFFER='two parts of the array differ', SUBTELOMERIC='near a chromosome end', PLOT_PROBLEM='labelling / scale / overlap problem', NOTHING='nothing beyond the class label')
G = {  # Gar family gallery: page -> (item, seen, tags, confidence, needs check)
 1: ('GarSat04', 'V1 / V2 switch at all 14 linked positions; inside V1 further blocks (77, 52, 85, 122) cut across the letter bar; position 196 striped by gaps in V2 (T run at the unit end)', 'SHARP_BLOCKS;BLOCKS_UNEXPLAINED;GAP_COLUMNS;PLOT_PROBLEM', 'seen clearly', 'V1 holds >= 3 independent position groups'),
 2: ('GarSat03', '25 letters of V1 as blocks; gap blocks at 102 (L11-L12) and 182 (V2); V2 small at the bottom', 'SHARP_BLOCKS;ARRAY_PRIVATE', 'seen clearly', 'between-array share 0.70'),
 3: ('GarSat49', 'top block of V1 (14 / 15 / 200) follows the copy-cluster bar, not the left bars; 14 and 15 adjacent', 'BLOCKS_UNEXPLAINED;GAP_COLUMNS', 'seen clearly', ''),
 4: ('GarSat154', 'only 3 linked positions, all at 2, 4, 5 of 991; three variants a / b / c', 'EDGE_CLUSTER;LENGTH_VARIANT', 'seen clearly', 'verified: unit 988 / 1,012 / 997 bp'),
 5: ('GarSat62', '8 of 20 linked positions in 1-15; V2 different over the whole start', 'EDGE_CLUSTER;LENGTH_VARIANT', 'seen clearly', 'verified: 1,012 / 1,039 / 947 / 856 bp'),
 6: ('GarSat91', 'one array, 34 linked positions, 6 sharp haplotypes', 'SHARP_BLOCKS;LENGTH_VARIANT', 'seen clearly', 'verified: domains along the array (z -3.6); unit 252 / 327 / 345 bp; same array as GarSat10002'),
 7: ('GarSat05', '34 arrays, one subfamily, yet 4-5 blocks shared by many arrays; >= 3 independent position groups', 'SHARED;BLOCKS_UNEXPLAINED', 'seen clearly', 'verified: between-array share 0.06'),
 8: ('GarSat15', '6 linked positions all in 30-59; two haplotypes (66 / 30 %) in 25 arrays', 'WINDOW_CLUSTER;SHARED;SHARP_BLOCKS', 'seen clearly', 'verified: window p 0.001'),
 9: ('GarSat115', '4 sharp haplotypes in 2 arrays, 3 position groups', 'SHARP_BLOCKS', 'seen clearly', 'neighbours GarSat03.V1.L02 head-to-tail (1,732 transitions)'),
 10: ('GarSat41', 'no linked positions; 10 variable positions follow the array bar (9 arrays, 9 signatures)', 'ARRAY_PRIVATE;PLOT_PROBLEM', 'seen clearly', 'verified: between-array share 0.88; x label runs into the how-to box'),
 11: ('GarSat10002', 'V2 = rows full of gaps (shorter unit); V1 variants in sharp blocks', 'GAP_COLUMNS;LENGTH_VARIANT;SHARP_BLOCKS', 'seen clearly', 'verified: 352-363 vs 255 bp; 97.6 % contained in / containing GarSat91'),
 12: ('GarSat278', 'two arrays = two subfamilies, 41 fixed differences', 'ARRAY_PRIVATE', 'seen clearly', 'GarSat10006 = 2 x GarSat278'),
 13: ('GarSat20001', 'all 8 linked positions in 3-93 of 255; staircase', 'EDGE_CLUSTER;STAIRCASE', 'seen clearly', 'gap-cut piece that neighbours GarSat04 head-to-tail (676 transitions)'),
 14: ('GarSat277', '22 of 39 linked positions in the last tenth; variant b differs wholesale at 777-930', 'EDGE_CLUSTER;LENGTH_VARIANT', 'seen clearly', 'verified: window p < 0.001; 16 % divergent segment + 6-bp length difference'),
 15: ('GarSat10004', '5 linked positions in 145-208 of 639', 'WINDOW_CLUSTER;MULTI_PERIOD', 'seen clearly', 'verified: 3 x 213 bp, sub-units 93-94 % to GarSat04'),
 16: ('GarSat29', 'all 14 linked positions in the second half (151-301)', 'WINDOW_CLUSTER;SHARP_BLOCKS;SHARED', 'seen clearly', 'verified: window p 0.002; rep 77 % self-identical at half a unit'),
 17: ('GarSat19', '62 bp, stripes; some blocks follow arrays', 'NOISE_SHORT;PLOT_PROBLEM', 'suggestive', ''),
 18: ('GarSat10008', 'two arrays = two subfamilies, 88 positions, noisy inside; tick labels unreadable', 'ARRAY_PRIVATE;MULTI_PERIOD;PLOT_PROBLEM', 'seen clearly', 'verified: 2 x 225 bp, 77 % to GarSat03'),
 19: ('GarSat06', '42 bp, stripes at 4 positions', 'NOISE_SHORT;MULTI_PERIOD', 'seen clearly', 'verified: 2 x 21 bp (100 %)'),
 20: ('GarSat10009', 'one array, 22 variable positions, no blocks at all', 'UNLINKED;MULTI_PERIOD', 'seen clearly', 'verified: 2 x 216 bp, 93 % to GarSat04'),
 21: ('GarSat10012', 'V1 / V2 defined by positions 3, 4, 10 only, in one array', 'EDGE_CLUSTER;LENGTH_VARIANT', 'seen clearly', 'verified: V1 190 bp, V2 243 bp'),
 22: ('GarSat114', 'one array, 8 variable positions, stripes without blocks', 'UNLINKED', 'seen clearly', ''),
 25: ('GarSat10016', 'one array, 34 linked positions, nested blocks', 'STAIRCASE;SHARP_BLOCKS', 'seen clearly', 'variants interleaved like shuffled'),
 29: ('GarSat20002', 'variant b switches at all 11 positions', 'SHARP_BLOCKS', 'seen clearly', 'gap-cut piece of GarSat05'),
 30: ('GarSat46', 'position 34 alternates T / C inside one array', 'NOISE_SHORT', 'suggestive', ''),
 31: ('GarSat157', 'one array, sharp blocks a / b / c', 'SHARP_BLOCKS;LENGTH_VARIANT', 'seen clearly', ''),
 32: ('GarSat37', 'linked positions 2, 141, 142, 151 of 151 = around the cut; 3 variants in 10 arrays', 'EDGE_CLUSTER;SHARED', 'seen clearly', 'no length difference (151 / 151 / 152)'),
 33: ('GarSat65', '7 subfamilies in 5 arrays, 41 positions, clean blocks', 'SHARP_BLOCKS;LENGTH_VARIANT', 'seen clearly', 'unit 146-187 bp between subfamilies'),
 35: ('GarSat158', '6 of 13 linked positions in 9-17', 'EDGE_CLUSTER;SHARP_BLOCKS', 'suggestive', ''),
 36: ('GarSat10025', 'variable positions 1, 21, 42 with gap stripes', 'NOISE_SHORT;MULTI_PERIOD', 'suggestive', 'verified: 3 x 21 bp (95 %)'),
 37: ('GarSat61', 'sharp blocks across arrays', 'SHARP_BLOCKS;MULTI_PERIOD', 'seen clearly', '2 x 39 bp (97 %)'),
 40: ('GarSat10032', 'variable positions 1, 3, 5, 7, 9; checkerboard between variants', 'EDGE_CLUSTER;LENGTH_VARIANT;GAP_COLUMNS', 'seen clearly', 'verified: unit 71 vs 57-63 bp (short repeat slipping at the unit start)'),
 45: ('GarSat10038', 'V1 / V2 at 3, 13, 23', 'MULTI_PERIOD;LENGTH_VARIANT', 'suggestive', '2 x 24 bp (100 %); V1 46 vs V2 41 bp'),
 48: ('GarSat48', 'no position varies', 'MULTI_PERIOD', 'seen clearly', 'verified: 74 = 2 x GarSat10039 (37 bp, 100 %)'),
 50: ('GarSat273', 'two triplets 29 bp apart (17, 18, 20 / 46, 47, 49); V1.a, V1.b, V2 = AAT|GGA, AAT|AAT, GGA|AAT', 'MULTI_PERIOD;PHASE', 'seen clearly', 'verified: 2 x 29 bp (100 %); states 63 / 30 / 57 copies; alternating along the array (z 3.2)'),
 52: ('GarSat36', 'columns 20 = 56 and 26 = 62 (36 bp apart)', 'MULTI_PERIOD', 'seen clearly', 'verified: 2 x 36 bp (100 %); both halves identical in 116 of 119 copies'),
 57: ('GarSat247', 'positions 15 and 45 (30 bp apart) striped together', 'MULTI_PERIOD', 'suggestive', '2 x 30 bp (100 %)'),
 59: ('GarSat28', 'grey staircase at the unit end (shorter copies)', 'GAP_COLUMNS', 'seen clearly', ''),
 60: ('GarSat10056', 'columns 15 / 17 / 18 repeat at 39 / 41 / 42 (24 bp apart)', 'MULTI_PERIOD', 'seen clearly', 'verified: 2 x 24 bp (100 %); halves identical in 140 of 148 copies'),
 72: ('GarSat10044', 'linked positions 3, 8, 10', 'EDGE_CLUSTER', 'suggestive', ''),
 78: ('GarSat50', 'two sharp blocks', 'SHARP_BLOCKS', 'seen clearly', ''),
 79: ('GarSat10131', 'V1 / V2 at 1, 24, 27', 'SHARP_BLOCKS', 'seen clearly', ''),
}
GN = {23, 24, 26, 27, 28, 34, 38, 39, 41, 42, 43, 44, 46, 47, 49, 51, 53, 54, 55, 56, 58, 61, 62, 63, 64, 65, 66, 67, 68, 69, 70, 71, 73, 74, 75, 76, 77, 80}
M = {
 1: ('MacSat03', '4 subfamilies; V1 itself in two halves (74, 195, 211) not separated by a bar; gap blocks at 12 and 25 (V2 / V3)', 'SHARP_BLOCKS;BLOCKS_UNEXPLAINED;ARRAY_PRIVATE;GAP_COLUMNS', 'seen clearly', 'between-array share 0.64; silhouette k = 5 as good as k = 2'),
 2: ('MacSat06', 'V1 / V2 clean; V1.b looked half-way to V2', 'SHARP_BLOCKS', 'seen clearly', 'contradicted: V1.b has the V2 base at 1 of 9 positions'),
 3: ('MacSat20001', '3 independent position groups = 3 arrays', 'SHARP_BLOCKS;ARRAY_PRIVATE', 'seen clearly', '90 % identical to GarSat49'),
 4: ('MacSat21', 'V1.L01 stripes without blocks; weak test', 'UNLINKED;LENGTH_VARIANT', 'seen clearly', 'unit 298-352 bp'),
 5: ('MacSat20002', 'all 5 linked positions in 168-204', 'WINDOW_CLUSTER;LENGTH_VARIANT', 'seen clearly', 'verified: window p 0.005; copied events 0 in 1-134'),
 6: ('MacSat169', '21 of 33 linked positions in the first tenth; V2 different over 2-123', 'EDGE_CLUSTER;LENGTH_VARIANT', 'seen clearly', 'verified: V1 904 / 891, V2 1,084 bp; domains along the array (z -8.6)'),
 7: ('MacSat167', '8 of 12 linked positions in 498-571', 'EDGE_CLUSTER', 'seen clearly', 'verified: window p 0.001'),
 8: ('MacSat109', 'one array, a / b sharp', 'SHARP_BLOCKS;LENGTH_VARIANT', 'seen clearly', 'a 945 vs b 853 bp; domains (z -10.8)'),
 9: ('MacSat33', 'blocks a / b / c in 2 arrays', 'SHARP_BLOCKS', 'seen clearly', 'neighbours its gap-cut pieces'),
 10: ('MacSat1272', '12 of 16 linked positions in 2-62', 'EDGE_CLUSTER;LENGTH_VARIANT', 'seen clearly', 'verified: V1 261, V2 242 bp'),
 11: ('MacSat20003', 'blocks; 2 arrays', 'SHARP_BLOCKS', 'seen clearly', 'gap-cut piece of MacSat33'),
 12: ('MacSat315', 'staircase of blocks', 'STAIRCASE', 'suggestive', ''),
 13: ('MacSat170', '106 linked positions; V2 / V3 with regular gap patterns', 'GAP_COLUMNS;LENGTH_VARIANT;EDGE_CLUSTER;PLOT_PROBLEM', 'seen clearly', 'verified: 1,178 / 1,031 / 956 bp; tick labels unreadable'),
 14: ('MacSat1287', 'L02 = block with a grey stretch 629-814', 'GAP_COLUMNS;LENGTH_VARIANT', 'seen clearly', 'unit 679-947 bp'),
 15: ('MacSat20004', 'V1 / V2', 'SHARP_BLOCKS', 'seen clearly', ''),
 16: ('MacSat168', 'variants a-d and mosaics', 'SHARP_BLOCKS;MULTI_PERIOD', 'seen clearly', '3 x 214 bp (88 %): known'),
 17: ('MacSat6336', '7 positions, staircase', 'STAIRCASE', 'seen clearly', ''),
 18: ('MacSat10002', 'stripes, weak blocks', 'UNLINKED;MULTI_PERIOD', 'seen clearly', 'verified: 3 x 225 bp (99 %), 76-78 % to MacSat03 / MacSat162'),
 19: ('MacSat6320', '754-bp unit with one variable position', 'NOTHING', 'seen clearly', ''),
 20: ('MacSat108', 'variant b differs at 12 positions all in 6-91', 'EDGE_CLUSTER', 'seen clearly', 'a 569 vs b 564 bp'),
 21: ('MacSat15', 'blocks', 'SHARP_BLOCKS', 'seen clearly', ''),
 22: ('MacSat10004', 'stripes and staircases', 'UNLINKED;MULTI_PERIOD', 'seen clearly', '3 x 185 bp (95 %)'),
 23: ('MacSat16', '54 bp, 65 arrays, stripes', 'NOISE_SHORT', 'seen clearly', ''),
 24: ('MacSat10005', 'all 35 linked positions in 1-129 of 661', 'EDGE_CLUSTER;LENGTH_VARIANT', 'seen clearly', 'verified: V1 661, V2 529 bp'),
 25: ('MacSat10009', 'variable positions 3, 123, 243, 323', 'UNLINKED', 'suggestive', 'not verified (no sub-period >= 0.72)'),
 26: ('MacSat161', 'V2 differs in 3-47', 'EDGE_CLUSTER', 'seen clearly', 'verified: window p 0.001; no length difference'),
 27: ('MacSat165', 'linked positions 89-158 only', 'WINDOW_CLUSTER;SHARP_BLOCKS', 'seen clearly', 'verified: window p 0.024'),
 28: ('MacSat10012', 'staircase', 'STAIRCASE;LENGTH_VARIANT', 'seen clearly', 'domains (z -12.2)'),
 29: ('MacSat38', 'sharp blocks', 'SHARP_BLOCKS;MULTI_PERIOD', 'seen clearly', '3 x 30 bp (98 %)'),
 31: ('MacSat10023', '4 letters = 4 arrays', 'ARRAY_PRIVATE', 'seen clearly', 'between-array share 0.93'),
 32: ('MacSat10024', 'V1 / V2 = 2 arrays', 'ARRAY_PRIVATE;LENGTH_VARIANT', 'seen clearly', '232 vs 194 bp'),
 41: ('MacSat1261', 'V1 / V2 at 8, 11, 13', 'EDGE_CLUSTER;MULTI_PERIOD', 'seen clearly', '2 x 33 bp (100 %)'),
 46: ('MacSat76', 'V1 / V2 at 41, 43, 57', 'SHARP_BLOCKS;MULTI_PERIOD', 'seen clearly', '2 x 33 bp (100 %)'),
}
MN = {30, 33, 34, 35, 36, 37, 38, 39, 40, 42, 43, 44, 45, 47, 48, 49, 50, 51, 52, 53, 54, 55, 56, 57, 58, 59, 60}
AM = {  # architecture Mac: page -> notes
 1: ('summary', 'footer text clipped at the right edge; LG20 axis cut at 1.83 Mb; olive = "other family" so different families share a colour', 'PLOT_PROBLEM', 'seen clearly', ''),
 2: ('LG01 Mac_SAT00059', 'V1 -, RTE in every unit; sat 5.3 kb, spacer 8.2 kb', 'FIXED_SPACER;SAT_PART_VARIES;RTE', 'seen clearly', 'spacer CV 0.00, sat CV 0.28'),
 6: ('LG05 Mac_SAT00380', 'V2; three strand blocks (+ - +) separated by two assembly gaps; sat 8.8 kb, spacer 3.4 kb', 'FIXED_SPACER;STRAND_SWITCH', 'seen clearly', 'unit 12.2 kb as in V1 arrays'),
 7: ('LG06 Mac_SAT00485', 'V4 -; other-family runs and one inverted run at 92-93 % of the locus, no gap', 'FIXED_SPACER;STRAND_SWITCH', 'seen clearly', ''),
 9: ('LG08 Mac_SAT00626', 'V3 +, RTE and 6-kb insert on the other strand', 'FIXED_SPACER;RTE', 'seen clearly', '22 type II units'),
 10: ('LG09 Mac_SAT00687', 'V1 without RTE; spacer of four parts on both strands', 'FIXED_SPACER', 'seen clearly', 'RTE units 0; unit 17.2 kb (largest)'),
 11: ('LG10 Mac_SAT00751', 'candidate centromere array = tRNA gene array, 94 kb', 'GENE_ARRAY;NOT_CANDIDATE_BUT_LARGE', 'seen clearly', 'MacSat03 P array of 320 kb on the same chromosome (p108)'),
 12: ('LG11 Mac_SAT00823', 'MacSat162; spacer of many small parts', 'FIXED_SPACER', 'seen clearly', 'top TE = TE_00003409 as in MacSat03 arrays'),
 13: ('LG12 Mac_SAT00868', 'V2; many short runs and one long run (370-470 kb); borderline P', 'FIXED_SPACER;SAT_PART_VARIES;HALVES_DIFFER', 'seen clearly', ''),
 15: ('LG14 Mac_SAT01029', 'V1 +; two inverted other-family runs at 78-86 %', 'FIXED_SPACER;STRAND_SWITCH', 'seen clearly', '4 switches, no gap'),
 19: ('LG18 Mac_SAT01280', 'MacSat10002; runs of 2-4 kb at irregular distances; margin 0.05', 'CLASS_LOOKS_OTHER;SAT_PART_VARIES;FIXED_SPACER', 'suggestive', 'sat CV 0.56 (highest of the Mac P arrays)'),
 21: ('LG20 Mac_SAT01417', 'MacSat10001 run of 250 kb next to the 5S array (1.5 Mb); strand switch at an assembly gap', 'GENE_ARRAY;STRAND_SWITCH;HALVES_DIFFER', 'seen clearly', 'MacSat10001 is not 5S-like (52 %)'),
 23: ('LG22 Mac_SAT01541', '5S array with a short inverted piece at 150 kb', 'GENE_ARRAY;STRAND_SWITCH;NOT_CANDIDATE_BUT_LARGE', 'seen clearly', 'MacSat03 P array of 237 kb on the same chromosome (p189)'),
 25: ('LG24 Mac_SAT01699', 'class S; MacSat6298 (-) and MacSat10002 (+) alternate, spacer pattern repeats about every 16 kb', 'CLASS_LOOKS_OTHER;TWO_FAMILY_UNIT;STRAND_SWITCH', 'suggestive', 'alternation share 0.6 (6 runs)'),
 27: ('LG26 Mac_SAT01859', 'V1 -; one inverted run near each end (1-4 % and 92-95 %)', 'FIXED_SPACER;STRAND_SWITCH;RTE', 'seen clearly', '4 switches, no gap'),
 70: ('LG04 Mac_SAT00353', 'two families alternate 12 times in 22.7 kb', 'TWO_FAMILY_UNIT', 'seen clearly', 'MacSat5609 / MacSat10535, alternation 1.0'),
 79: ('LG06 Mac_SAT00496', '28S rRNA inside the interruptions = rDNA units, class P', 'CLASS_LOOKS_OTHER;GENE_ARRAY;TWO_FAMILY_UNIT', 'seen clearly', '10 rRNA features'),
 108: ('LG10 Mac_SAT00744', 'MacSat03.V2 P array, 321 kb, not the candidate centromere array', 'NOT_CANDIDATE_BUT_LARGE;FIXED_SPACER', 'seen clearly', ''),
 189: ('LG22 Mac_SAT01548', 'MacSat03.V2 P array, 237 kb, not the candidate centromere array', 'NOT_CANDIDATE_BUT_LARGE;FIXED_SPACER', 'seen clearly', ''),
 172: ('LG20 Mac_SAT01422', 'MacSat168: runs of 10-25 kb with the same spacer; class I', 'FIXED_SPACER;SAT_PART_VARIES', 'seen clearly', '28 runs; run-end copies deviant'),
 205: ('LG24 Mac_SAT01701', 'short MacSat03.V1 array inside the candidate interval', 'NOTHING', 'seen clearly', ''),
 178: ('LG20 Mac_SAT01440', 'two families alternate, class C borderline', 'TWO_FAMILY_UNIT', 'suggestive', ''),
 209: ('LG24 Mac_SAT01735', 'MacSat33 single run of 471 kb', 'NOTHING', 'seen clearly', ''),
 218: ('LG26 Mac_SAT01848', 'runs on + then on - strand', 'STRAND_SWITCH;HALVES_DIFFER', 'suggestive', ''),
}
AG = {
 1: ('summary', 'same remarks as Mac summary', 'PLOT_PROBLEM', 'seen clearly', ''),
 4: ('LG03 Gar_SAT00231', 'GarSat03.V2 -, 5 units, RTE on the satellite strand; other family at the left end', 'FIXED_SPACER;RTE;HALVES_DIFFER', 'seen clearly', 'RTE 5 units, rel +'),
 5: ('LG04 Gar_SAT00280', '5S array, + then - strand without gap', 'GENE_ARRAY;STRAND_SWITCH;NOT_CANDIDATE_BUT_LARGE', 'seen clearly', 'GarSat03 P array 236 kb on LG04 (p55)'),
 7: ('LG06 Gar_SAT00406', 'P; satellite runs of 5-60 kb between spacers of 13.9 kb', 'FIXED_SPACER;SAT_PART_VARIES;CLASS_LOOKS_OTHER', 'seen clearly', 'spacer CV 0.00, sat CV 0.26'),
 11: ('LG10 Gar_SAT00658', 'P borderline; mosaic spacer of constant order', 'FIXED_SPACER;SAT_PART_VARIES', 'seen clearly', ''),
 13: ('LG12 Gar_SAT00747', 'I borderline; same kind of spacer as the P arrays', 'FIXED_SPACER;SAT_PART_VARIES;CLASS_LOOKS_OTHER', 'seen clearly', 'spacer CV 0.00, sat CV 0.81'),
 17: ('LG16 Gar_SAT00966', 'GarSat04 - then + after an assembly gap; gene-array run at the end', 'STRAND_SWITCH;HALVES_DIFFER', 'seen clearly', 'gene run = GarSat10016 (tRNA label)'),
 18: ('LG17 Gar_SAT01022', 'GarSat10004 between two gene-array runs', 'GENE_ARRAY;HALVES_DIFFER', 'seen clearly', 'GarSat10004 / GarSat10009 = 3 x / 2 x GarSat04-like units; gene run GarSat10001 (tRNA label)'),
 20: ('LG19 Gar_SAT01121', 'I borderline; RTE on the other strand in 8 units', 'FIXED_SPACER;RTE;SAT_PART_VARIES', 'seen clearly', ''),
 22: ('LG21 Gar_SAT01241', 'P; mosaic spacer', 'FIXED_SPACER', 'seen clearly', ''),
 24: ('LG23 Gar_SAT01364', 'I borderline; RTE in 9 units', 'FIXED_SPACER;RTE;SAT_PART_VARIES', 'seen clearly', ''),
 25: ('LG24 Gar_SAT01388', 'GarSat10002 runs then GarSat91', 'HALVES_DIFFER', 'seen clearly', 'one sequence, two unit lengths'),
 26: ('LG25 Gar_SAT01447', 'I borderline; long and short runs', 'SAT_PART_VARIES;FIXED_SPACER', 'seen clearly', ''),
 27: ('LG26 Gar_SAT01489', 'interrupted left edge, continuous rest', 'HALVES_DIFFER;STRAND_SWITCH', 'seen clearly', ''),
 29: ('LG28 Gar_SAT01588', 'P; 13 units', 'FIXED_SPACER', 'seen clearly', ''),
 33: ('LG01 Gar_SAT00060', 'GarSat03.V2 P, 257 kb, not candidate', 'NOT_CANDIDATE_BUT_LARGE;FIXED_SPACER', 'seen clearly', ''),
 39: ('LG02 Gar_SAT00129', 'GarSat03 I, 335 kb, RTE in every unit', 'NOT_CANDIDATE_BUT_LARGE;RTE;FIXED_SPACER', 'seen clearly', 'RTE 9 units, rel -'),
 50: ('LG03 Gar_SAT00225', 'GarSat05: runs every ~3 kb with a short TE piece; class C', 'CLASS_LOOKS_OTHER;FIXED_SPACER', 'suggestive', '26 runs; same_te_share 0.64'),
 51: ('LG03 Gar_SAT00232', 'GarSat03 I inside the candidate interval, RTE', 'RTE;FIXED_SPACER', 'seen clearly', ''),
 55: ('LG04 Gar_SAT00267', 'GarSat03 P, 236 kb, not candidate', 'NOT_CANDIDATE_BUT_LARGE;FIXED_SPACER', 'seen clearly', ''),
 66: ('LG05 Gar_SAT00326', 'GarSat03 (+) and GarSat10008 (-) alternate with a regular spacer; class S borderline', 'CLASS_LOOKS_OTHER;TWO_FAMILY_UNIT;STRAND_SWITCH;FIXED_SPACER', 'seen clearly', 'alternation 0.71 in 15 runs'),
 77: ('LG07 Gar_SAT00452', 'GarSat03.V2: + runs then - runs; RTE flips with the satellite', 'STRAND_SWITCH;RTE;HALVES_DIFFER', 'seen clearly', 'RTE 10 units'),
 88: ('LG09 Gar_SAT00591', 'three short runs with spacers at the left edge, then 600 kb continuous', 'HALVES_DIFFER;NOT_CANDIDATE_BUT_LARGE', 'seen clearly', 'larger than the LG09 candidate'),
 113: ('LG13 Gar_SAT00830', 'GarSat03 with GarSat10008 runs, RTE and insert hits', 'TWO_FAMILY_UNIT;RTE;NOT_CANDIDATE_BUT_LARGE', 'seen clearly', 'RTE 7 units'),
 120: ('LG14 Gar_SAT00864', 'GarSat03.V2 P, not candidate', 'NOT_CANDIDATE_BUT_LARGE;FIXED_SPACER', 'seen clearly', ''),
 127: ('LG15 Gar_SAT00904', 'GarSat03 with a small other-family run in every spacer', 'TWO_FAMILY_UNIT;FIXED_SPACER', 'seen clearly', ''),
 136: ('LG16 Gar_SAT00975', 'GarSat03 I, 467 kb, RTE in every unit', 'NOT_CANDIDATE_BUT_LARGE;RTE;FIXED_SPACER;SAT_PART_VARIES', 'seen clearly', 'RTE 17 units'),
 141: ('LG17 Gar_SAT01016', 'GarSat03 I, 250 kb, RTE', 'NOT_CANDIDATE_BUT_LARGE;RTE;FIXED_SPACER', 'seen clearly', 'RTE 12 units'),
 148: ('LG18 Gar_SAT01084', 'GarSat03 (-) with GarSat10202 (+) run and RTE in every spacer; P', 'TWO_FAMILY_UNIT;RTE;FIXED_SPACER;NOT_CANDIDATE_BUT_LARGE', 'seen clearly', 'alternation 0.81; RTE 15 units'),
 182: ('LG27 Gar_SAT01506', '28S / 18S rRNA between GarSat282 runs = rDNA units, class I', 'CLASS_LOOKS_OTHER;GENE_ARRAY', 'seen clearly', '4 rRNA features'),
 183: ('LG27 Gar_SAT01507', 'two families with mosaic spacer; teal used for a family other than GarSat03', 'TWO_FAMILY_UNIT;PLOT_PROBLEM', 'suggestive', ''),
}
rows = []
def add(f, page, item, seen, tags, conf, check, how): rows.append([f, page, item, seen, tags, conf, check, how])
def idx(g): return {int(r['page']): r for r in csv.DictReader(open(f'{O}/pages/arch_{g}_index.tsv'), delimiter='\t')}
import collections
for g, N, D, NO, names in (('Gar', 81, G, GN, None), ('Mac', 62, M, MN, None)):
    order = [r['family'] for r in sorted((r for r in csv.DictReader(open(f'{V}/denovo_final_2026-11-17/{g}/families.tsv'), delimiter='\t') if os.path.exists(f"{V}/denovo_final_2026-11-17/{g}/gallery/png/{r['family']}.png")), key=lambda r: -int(r['confident_bp']))]
    f = f'denovo_final_2026-11-17/{g}/gallery/family_gallery_{g}_v3.pdf'
    single = set(range(1, 27)) if g == 'Gar' else set(range(1, 7))
    for p in range(1, N + 1):
        how = 'single' if p in single else 'sheet (2 x 3)'
        if (g == 'Gar' and p == 81) or (g == 'Mac' and p in (61, 62)): add(f, p, order[p - 1], '', '', '', '', 'not inspected'); continue
        if p in D: add(f, p, *D[p], how)
        else: add(f, p, order[p - 1], 'short unit, stripes at a few positions, no block structure' if p in NO else 'no pattern noted', 'NOISE_SHORT' if p in NO else 'NOTHING', 'seen clearly', '', how)
cen_generic = {'Mac': 'MacSat03 composite unit: satellite part + recurrent spacer (TE_00003409 backbone), one strand', 'Gar': ''}
for g, D in (('Mac', AM), ('Gar', AG)):
    f = f'architecture_2026-11-17/architecture_gallery_{g}.pdf'; I = idx(g)
    for p in sorted(I):
        r = I[p]; cen = r['candidate_centromere'] == '1'; cl = r['class']
        how = 'single' if p <= 2 or (g == 'Mac' and p == 6) else ('sheet (2 x 3, upper half)' if cen else ('sheet (2 x 4, upper half)' if cl in 'PI' else 'sheet (3 x 6, overview track)'))
        if p in D: it, seen, tags, conf, chk = D[p]; add(f, p, it + f' class {cl}' if p > 1 else it, seen, tags, conf, chk, how)
        elif cen: add(f, p, f"{r['locus']} class {cl} (candidate centromere array)", {'P': 'composite periodic unit, constant spacer, satellite part varies', 'C': 'continuous, few interruptions', 'G': 'gene array', 'R': 'single run', 'I': 'recurrent spacer, irregular satellite part', 'V': 'two families / subfamilies in sequence', 'S': 'scattered'}[cl], {'P': 'FIXED_SPACER;SAT_PART_VARIES', 'I': 'FIXED_SPACER;SAT_PART_VARIES', 'G': 'GENE_ARRAY'}.get(cl, 'NOTHING'), 'seen clearly', '', how)
        else: add(f, p, f"{r['locus']} class {cl}", {'S': 'scattered short runs (mostly AC-type simple repeats) in a wide span', 'I': 'small locus of 2-6 runs of different families'}.get(cl, 'as the class says'), {'S': 'SUBTELOMERIC', 'G': 'GENE_ARRAY'}.get(cl, 'NOTHING'), 'seen clearly' if cl in 'PI' else 'suggestive', 'class-level number, not read from the page: 68 of 72 Mac / 14 of 20 Gar class-S loci within 2 Mb of a chromosome end' if cl == 'S' else ('class-level number: 25 of 36 Mac / 28 of 44 Gar class-I loci within 2 Mb of a chromosome end' if cl == 'I' else ''), how)
other = [
 ('denovo_v3_2026-11-16/Gar/msa/msa_top_families_Gar.png', 1, '10 largest Gar families', 'gap blocks = length variants (GarSat154 C03 1,223 bp, GarSat62 L02 837 bp, GarSat91 252-353 bp); family name printed over the statistics for GarSatLowC_AC / GarSatMicro_AC', 'LENGTH_VARIANT;PLOT_PROBLEM', 'seen clearly', '', 'single'),
 ('denovo_v3_2026-11-16/Mac/msa/msa_top_families_Mac.png', 1, '10 largest Mac families', '', '', '', '', 'not inspected'),
 ('denovo_v3_2026-11-16/Gar/period_dotplot.png', 1, 'GarSat154, GarSat62, GarSat04', 'GarSat62 diagonals broken and offset (two unit lengths); title says 6 kb and 40 kb in one line', 'LENGTH_VARIANT;PLOT_PROBLEM', 'seen clearly', '', 'single'),
 ('denovo_v3_2026-11-16/Gar/period_check.png', 1, 'GarSat154, GarSat62, GarSat04', 'ungapped self-comparison: peaks reach only 0.4 for a 99 % identical family; y axis to 1.0', 'PLOT_PROBLEM', 'seen clearly', '', 'single'),
 ('positional_pilot_2026-11-17/positional_pilot.png', 1, 'GarSat03, MacSat03, MacSat06', 'pilot shows 8 GarSat03 groups; the final gallery has 2 subfamilies', 'SHARP_BLOCKS;PLOT_PROBLEM', 'seen clearly', 'two figures of the same family disagree in group number', 'single'),
 ('cut_curve_2026-11-17/cut_curve.png', 1, 'cut curve', 'legend text crossed by the 75 / 80 % lines; Mac bp-weighted family number jumps at 78-80 %', 'PLOT_PROBLEM', 'seen clearly', '', 'single'),
 ('gapcut_2026-11-17/family_gap_cut.png', 1, 'gap cut, 16 families', 'y ticks as 2 x 10^0, 3 x 10^0 for counts of pieces; each panel its own log scale', 'PLOT_PROBLEM', 'seen clearly', 'gap-cut pieces neighbour their parent head-to-tail (MacSat33: 2,632 transitions)', 'single'),
 ('exploratory_context_2026-11-17/context_layer.png', 1, 'context layer', 'symlog x axis in A; violins with n = 3 in B; GarSat03 with 8 pilot groups in C; one label clipped at the left', 'PLOT_PROBLEM', 'seen clearly', '', 'single'),
 ('exploratory_context_2026-11-17/substitution_spectrum.png', 1, 'substitution spectrum', 'three panel titles run into each other; legend over a bar; G>C as high as G>A in Gar while C>G is low (223 events)', 'PLOT_PROBLEM', 'seen clearly', 'strand asymmetry of G>C vs C>G not seen in the private spectrum (mutation_rates summary is strand-symmetric)', 'single'),
 ('exploratory_context_2026-11-17/mutation_rates/mutation_rates_summary.png', 1, 'private / copied spectrum', 'strand-symmetric pairs; Mac: G>T and C>A above T>C and A>G; bar order differs between genomes', 'PLOT_PROBLEM', 'seen clearly', 'private rate depends on the grouping (MacSat03 49 groups 0.0049, MacSat06 5 groups 0.0150)', 'single'),
 ('exploratory_context_2026-11-17/array_view/MacSat168_array_view.png', 1, 'MacSat168', 'changes come in row bands (whole copies deviant over 1-130) and the last 12 rows are dense; x axis without numbers', 'HALVES_DIFFER;PLOT_PROBLEM', 'seen clearly', 'verified: run-end copies median 18 vs 4 differences; last 12 copies mean 26.7 vs 10.1', 'single'),
 ('exploratory_context_2026-11-17/array_view/MacSat168_column_composition.png', 1, 'MacSat168', 'baseline of minor bases raised in the first ~70 positions', 'EDGE_CLUSTER', 'seen clearly', '', 'single'),
 ('exploratory_context_2026-11-17/array_view/MacSat168_cut_shift_test.png', 1, 'MacSat168', 'excess follows the cut (as recorded)', 'EDGE_CLUSTER', 'seen clearly', 'confirmed', 'single'),
 ('exploratory_context_2026-11-17/array_view/GarSat49_cut_shift_test.png', 1, 'GarSat49', 'excess follows the cut (as recorded)', 'EDGE_CLUSTER', 'seen clearly', 'confirmed', 'single'),
 ('architecture_2026-11-17/architecture_summary_Mac.png', 1, 'Mac candidate centromere arrays', 'all P arrays the same unit scale; LG10 / LG20 / LG22 gene arrays; footer clipped', 'FIXED_SPACER;PLOT_PROBLEM', 'seen clearly', '', 'single'),
 ('architecture_2026-11-17/architecture_summary_Gar.png', 1, 'Gar candidate centromere arrays', 'GarSat04 arrays continuous, GarSat03 arrays either continuous or interrupted; RTE ticks on LG03, LG19, LG23', 'RTE;FIXED_SPACER', 'seen clearly', '', 'single'),
 ('architecture_2026-11-17/assoc_graph_coarse_Mac.png', 1, 'feature associations', 'MacSat03.V1-V4, MacSat162 all joined to TE_00003409; labels overlap', 'FIXED_SPACER;PLOT_PROBLEM', 'seen clearly', '', 'single'),
 ('architecture_2026-11-17/assoc_graph_coarse_Gar.png', 1, 'feature associations', 'GarSat03.V1 hub of 8 TE families', 'FIXED_SPACER', 'seen clearly', '', 'single'),
 ('architecture_2026-11-17/assoc_graph_fine_Mac.png', 1, 'feature associations', 'TE_00003409 hub; RTE and insert attached', 'FIXED_SPACER;RTE', 'seen clearly', '', 'single'),
 ('architecture_2026-11-17/assoc_graph_fine_Gar.png', 1, 'feature associations', 'ring of ~17 spacer parts in fixed order through GarSat03.V1; a second module (TE_12 / 103 / 73 / 26 / 21) present in both orientations; legend over labels', 'FIXED_SPACER;RTE;PLOT_PROBLEM', 'seen clearly', 'Gar RTE: same strand as the satellite in 6 loci, other strand in 4', 'single'),
 ('architecture_2026-11-17/monomer_graph/monomer_graph_Gar_letter.png', 1, 'monomer communities', 'GarSat10004-GarSat10009, GarSat91-GarSat10002, GarSat04.V2-GarSat20001, GarSat03.V1.L02-GarSat115 are head-to-tail neighbours', 'TWO_FAMILY_UNIT;MULTI_PERIOD', 'seen clearly', 'verified in the edge table (134, 433, 676, 1,732 transitions)', 'single'),
 ('architecture_2026-11-17/monomer_graph/monomer_graph_Mac_letter.png', 1, 'monomer communities', 'MacSat33 with its gap-cut pieces 20003 / 20004 / 20005; MacSat10001-MacSat1272', 'TWO_FAMILY_UNIT', 'seen clearly', 'verified (2,632 and 961 transitions)', 'single'),
 ('architecture_2026-11-17/monomer_graph/monomer_graph_Mac_family.png', 1, 'monomer communities', '', '', '', '', 'not inspected'),
 ('run_75pct_2026-11-16/ideograms/Mac_ideogram_with_locations_v4.8.png', 1, 'Mac ideogram', 'LG10, LG20, LG22: "no satellite run in the call"; red MacSat03 block outside the box on LG10 and LG22; third naming scheme (CmaSat001-225); x axis to 75 Mb', 'NOT_CANDIDATE_BUT_LARGE;PLOT_PROBLEM', 'seen clearly', '', 'single'),
 ('run_75pct_2026-11-16/ideograms/Gar_ideogram_with_locations_v4.8.png', 1, 'Gar ideogram', 'many chromosomes with one blue (GarSat04) and one red (GarSat03) block far apart; satellite share in the interval 88-100 % or 26-58 %', 'NOT_CANDIDATE_BUT_LARGE', 'seen clearly', '9 of 28 chromosomes with both >= 100 kb', 'single'),
 ('run_75pct_2026-11-16/metrics59h/59h_satellitome.png', 1, 'satellitome metrics', 'title says "final v4.7 catalogue" inside the v4.8 fresh run', 'PLOT_PROBLEM', 'seen clearly', 'check which catalogue was plotted', 'single'),
 ('run_75pct_2026-11-16/benchmarks/figures/bench_gates.png', 1, 'QC gates', 'legend drawn over the bars', 'PLOT_PROBLEM', 'seen clearly', '', 'single'),
 ('run_75pct_2026-11-16/benchmarks/figures/bench_interruptions.png', 1, 'interruptions', 'Mac: TE_insertion turns into missed_TE_54 at class cut 0.7', 'NOTHING', 'seen clearly', '', 'single'),
 ('run_75pct_2026-11-16/benchmarks/figures/bench_gene_arrays.png', 1, 'gene arrays', 'names overlap at the top; GarSat04 labelled (tRNA)', 'PLOT_PROBLEM', 'seen clearly', '', 'single'),
 ('run_75pct_2026-11-16/benchmarks/figures/bench_k_choice.png', 1, 'K choice', 'right panel title "(k = 6)" unclear', 'PLOT_PROBLEM', 'suggestive', '', 'single'),
 ('run_75pct_2026-11-16/benchmarks/figures/bench_val56.png', 1, 'background check', 'headline "not a sensitive choice" but Mac runs kept fall from 94.5 to 78.5 %; truncated y axes', 'PLOT_PROBLEM', 'seen clearly', '', 'single'),
 ('run_75pct_2026-11-16/benchmarks/figures/bench_band_test.png', 1, '', '', '', '', '', 'not inspected'),
 ('run_75pct_2026-11-16/benchmarks/figures/bench_te_layer.png', 1, '', '', '', '', '', 'not inspected'),
 ('run_75pct_2026-11-16/library_pair_check/pair_*.png (13 files)', 0, '', '', '', '', '', 'not inspected'),
 ('figures/execution_order_v48_fresh_p1.png, _p2.png', 0, '', '', '', '', '', 'not inspected'),
 ('denovo_graph_2026-11-15/Gar/msa/msa_top_families_Gar.png (superseded build)', 0, '', '', '', '', '', 'not inspected'),
]
mut = {2: ('GarSat03', 'even profile, peak at 207; copied events everywhere'), 3: ('GarSat04', 'hot at 10-20, 122, 155-158'), 4: ('GarSat10018', '20-bp unit'), 5: ('GarSat06', 'peaks at 2, 4, 19 repeat at 23, 25, 40'), 6: ('GarSat05', 'isolated peaks'), 7: ('GarSat233', ''), 8: ('GarSat49', ''), 9: ('GarSat19', ''),
       10: ('GarSat15', 'new changes in 1-80 and 165-206, almost none in 85-160'), 11: ('GarSat56', ''), 12: ('GarSat46', ''), 13: ('GarSat10031', ''), 14: ('GarSat10033', ''), 15: ('GarSat10025', ''), 16: ('GarSat115', ''),
       17: ('MacSat03', 'copied events sparse in 76-140'), 18: ('MacSat06', 'high rate everywhere'), 19: ('MacSat16', ''), 20: ('MacSat20002', 'copied events only in 135-221'), 21: ('MacSat21', 'high in 1-55 and 175-250'), 22: ('MacSat20001', 'hot at 153-175'), 23: ('MacSat15', '')}
chk = {5: 'verified: r = 0.93 at a 21-bp shift', 17: 'verified: 1.31 vs 4.59 copied events per bp', 20: 'verified: 0 copied events in 1-134', 10: 'copied events 0 in 85-160 (7 elsewhere; too few to test)', 21: 'not supported: r = -0.13 at 167 bp', 15: 'r = 0.49 at 21 bp (p 0.014)'}
for p, (it, seen) in mut.items():
    other.append(('exploratory_context_2026-11-17/mutation_rates/mutation_rates.pdf', p, it, seen or 'no pattern noted; empty lower panel drawn with an axis from -0.05 to 0.05 where no copied event exists', ('WINDOW_CLUSTER' if p in (10, 17, 20) else 'MULTI_PERIOD' if p in (5, 15) else 'NOTHING'), 'seen clearly' if seen else 'suggestive', chk.get(p, ''), 'sheet (2 x 3)'))
other.append(('exploratory_context_2026-11-17/mutation_rates/mutation_rates.pdf', 1, 'summary', 'same picture as mutation_rates_summary.png', 'NOTHING', 'seen clearly', '', 'not rendered separately'))
for o in other: add(*o)
with open(O + '/inspection_ledger.tsv', 'w', newline='\n', encoding='utf-8') as fh:
    fh.write('file\tpage\titem\twhat_is_seen\tpattern_tags\tconfidence\tneeds_check_or_result\thow_inspected\n')
    for r in rows: fh.write('\t'.join(str(x) for x in r) + '\n')
with open(O + '/pattern_tags.tsv', 'w', newline='\n', encoding='utf-8') as fh:
    fh.write('tag\tmeaning\tpages\n'); c = collections.Counter(t for r in rows for t in r[4].split(';') if t)
    for t, m in TAGS.items(): fh.write(f'{t}\t{m}\t{c[t]}\n')
h = collections.Counter(('not inspected' if r[7].startswith('not') else 'single' if r[7] == 'single' else 'sheet') for r in rows)
print(len(rows), 'rows', dict(h)); print(c.most_common())
