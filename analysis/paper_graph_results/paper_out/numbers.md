# Numbers for the Results (Pandia [pandia_graph] vs circuclust vs MARS vs anvi'o)

Main benchmark: 142 cases; records: pandia 142, circuclust 142, circuclust_id03 142, mars 142, anvio 142, input 142

## 1. Per-case ranking (orientation, then entropy; |diff| <= 5e-4 tie; failure loses)

- **Pandia vs MARS**: P wins 76 ({'orientation': 74, 'entropy': 2}), M wins 0 ({}), ties 66 (by kind/mode {'sim R': 45, 'emp R': 21}); max |entropy diff| among ties 0.00044; missing 0
  - by kind/mode: {'emp R': {'tie': 21, 'a_wins': 9}, 'emp R+PI': {'a_wins': 5}, 'emp R+RC': {'a_wins': 27}, 'sim R': {'tie': 45}, 'sim R+RC': {'a_wins': 35}}
  - cases won by P on entropy: emp_eutheria_shift_r0 [went_P=0.1487, went_M=0.1545]; emp_tetrapoda_shift_r0 [went_P=0.1786, went_M=0.1851]
- **Pandia vs circuclust (id 0.5)**: P wins 10 ({'entropy': 9, 'orientation': 1}), C wins 5 ({'entropy': 5}), ties 127 (by kind/mode {'sim R': 45, 'sim R+RC': 34, 'emp R': 24, 'emp R+RC': 21, 'emp R+PI': 3}); max |entropy diff| among ties 0.00043; missing 0
  - by kind/mode: {'emp R': {'tie': 24, 'b_wins': 1, 'a_wins': 5}, 'emp R+PI': {'tie': 3, 'b_wins': 2}, 'emp R+RC': {'tie': 21, 'a_wins': 5, 'b_wins': 1}, 'sim R': {'tie': 45}, 'sim R+RC': {'tie': 34, 'b_wins': 1}}
  - cases won by C: sim_n10_d0.4_shift_rc_r0 [entropy: went_P=0.2528, went_C=0.2518]; emp_suina_shift_partial_r1 [entropy: went_P=0.1902, went_C=0.1889]; emp_suina_shift_partial_r2 [entropy: went_P=0.1358, went_C=0.1346]; emp_animals10_shift_r0 [entropy: went_P=0.3105, went_C=0.3099]; emp_animals10_shift_rc_r1 [entropy: went_P=0.3114, went_C=0.3099]
  - cases won by P on entropy: emp_animals10_shift_r2 [went_P=0.3099, went_C=0.3110]; emp_animals10_shift_r3 [went_P=0.3099, went_C=0.3105]; emp_animals10_shift_rc_r0 [went_P=0.3099, went_C=0.3112]; emp_animals10_shift_rc_r2 [went_P=0.3103, went_C=0.3114]; emp_animals10_shift_rc_r3 [went_P=0.3099, went_C=0.3114]; emp_mammals22_shift_rc_r0 [went_P=0.1952, went_C=0.1958]; emp_mammalia_shift_r0 [went_P=0.1839, went_C=0.1870]; emp_tetrapoda_shift_r0 [went_P=0.1786, went_C=0.1859]; emp_sarcopterygii_shift_r0 [went_P=0.1758, went_C=0.2081]
- **Pandia vs circuclust (id 0.3)**: P wins 7 ({'entropy': 7}), C3 wins 7 ({'entropy': 7}), ties 128 (by kind/mode {'sim R': 45, 'sim R+RC': 34, 'emp R': 25, 'emp R+RC': 21, 'emp R+PI': 3}); max |entropy diff| among ties 0.00047; missing 0
  - by kind/mode: {'emp R': {'tie': 25, 'b_wins': 2, 'a_wins': 3}, 'emp R+PI': {'tie': 3, 'b_wins': 2}, 'emp R+RC': {'tie': 21, 'a_wins': 4, 'b_wins': 2}, 'sim R': {'tie': 45}, 'sim R+RC': {'tie': 34, 'b_wins': 1}}
  - cases won by C3: sim_n10_d0.4_shift_rc_r0 [entropy: went_P=0.2528, went_C3=0.2518]; emp_suina_shift_partial_r1 [entropy: went_P=0.1902, went_C3=0.1889]; emp_suina_shift_partial_r2 [entropy: went_P=0.1358, went_C3=0.1346]; emp_animals10_shift_r0 [entropy: went_P=0.3105, went_C3=0.3099]; emp_animals10_shift_rc_r1 [entropy: went_P=0.3114, went_C3=0.3099]; emp_tetrapoda_shift_r0 [entropy: went_P=0.1786, went_C3=0.1764]; emp_sarcopterygii_shift_rc_r0 [entropy: went_P=0.1786, went_C3=0.1764]
  - cases won by P on entropy: emp_animals10_shift_r2 [went_P=0.3099, went_C3=0.3110]; emp_animals10_shift_r3 [went_P=0.3099, went_C3=0.3105]; emp_animals10_shift_rc_r0 [went_P=0.3099, went_C3=0.3112]; emp_animals10_shift_rc_r2 [went_P=0.3103, went_C3=0.3114]; emp_animals10_shift_rc_r3 [went_P=0.3099, went_C3=0.3114]; emp_mammals22_shift_rc_r0 [went_P=0.1952, went_C3=0.1958]; emp_mammalia_shift_r0 [went_P=0.1839, went_C3=0.1870]
- **circuclust (id 0.5) vs MARS**: C wins 75 ({'orientation': 74, 'entropy': 1}), M wins 1 ({'entropy': 1}), ties 66 (by kind/mode {'sim R': 45, 'emp R': 21}); max |entropy diff| among ties 0.00048; missing 0
  - by kind/mode: {'emp R': {'tie': 21, 'a_wins': 8, 'b_wins': 1}, 'emp R+PI': {'a_wins': 5}, 'emp R+RC': {'a_wins': 27}, 'sim R': {'tie': 45}, 'sim R+RC': {'a_wins': 35}}
  - cases won by M: emp_tetrapoda_shift_r0 [entropy: went_C=0.1859, went_M=0.1851]
  - cases won by C on entropy: emp_eutheria_shift_r0 [went_C=0.1485, went_M=0.1545]
- **circuclust (id 0.5) vs circuclust (id 0.3)**: C wins 0 ({}), C3 wins 3 ({'entropy': 2, 'orientation': 1}), ties 139 (by kind/mode {'sim R': 45, 'sim R+RC': 35, 'emp R': 28, 'emp R+RC': 26, 'emp R+PI': 5}); max |entropy diff| among ties 0.00000; missing 0
  - by kind/mode: {'emp R': {'tie': 28, 'b_wins': 2}, 'emp R+PI': {'tie': 5}, 'emp R+RC': {'tie': 26, 'b_wins': 1}, 'sim R': {'tie': 45}, 'sim R+RC': {'tie': 35}}
  - cases won by C3: emp_tetrapoda_shift_r0 [entropy: went_C=0.1859, went_C3=0.1764]; emp_sarcopterygii_shift_r0 [entropy: went_C=0.2081, went_C3=0.1753]; emp_sarcopterygii_shift_rc_r0 [orientation: orient_C=0.9485, orient_C3=1.0000]
- **Pandia vs anvi'o**: P wins 65 ({'entropy': 26, 'failure': 39}), A wins 2 ({'entropy': 2}), ties 75 (by kind/mode {'sim R': 20, 'sim R+RC': 13, 'emp R': 20, 'emp R+RC': 19, 'emp R+PI': 3}); max |entropy diff| among ties 0.00049; missing 0
  - by kind/mode: {'emp R': {'tie': 20, 'a_wins': 9, 'b_wins': 1}, 'emp R+PI': {'tie': 3, 'b_wins': 1, 'a_wins': 1}, 'emp R+RC': {'tie': 19, 'a_wins': 8}, 'sim R': {'a_wins': 25, 'tie': 20}, 'sim R+RC': {'tie': 13, 'a_wins': 22}}
  - cases won by A: emp_suina_shift_partial_r2 [entropy: went_P=0.1358, went_A=0.1346]; emp_haplorrhini_shift_r0 [entropy: went_P=0.1410, went_A=0.1404]
  - cases won by P because anvi'o failed: 39
  - cases won by P on entropy: sim_n10_d0.02_shift_r0 [went_P=0.0363, went_A=0.0374]; sim_n10_d0.1_shift_r0 [went_P=0.1235, went_A=0.1246]; sim_n10_d0.1_shift_r1 [went_P=0.1155, went_A=0.1172]; sim_n10_d0.2_shift_r1 [went_P=0.2011, went_A=0.2040]; sim_n10_d0.2_shift_r2 [went_P=0.1750, went_A=0.1776]; sim_n10_d0.2_shift_r3 [went_P=0.1847, went_A=0.1865]; sim_n10_d0.2_shift_r4 [went_P=0.1888, went_A=0.1913]; sim_n10_d0.1_shift_rc_r0 [went_P=0.1242, went_A=0.1249]; sim_n10_d0.1_shift_rc_r2 [went_P=0.1343, went_A=0.1350]; sim_n10_d0.1_shift_rc_r4 [went_P=0.1231, went_A=0.1243]; sim_n10_d0.2_shift_rc_r0 [went_P=0.1902, went_A=0.1913]; sim_n10_d0.2_shift_rc_r1 [went_P=0.1894, went_A=0.1925]; sim_n10_d0.2_shift_rc_r2 [went_P=0.2022, went_A=0.2062]; sim_n10_d0.2_shift_rc_r3 [went_P=0.1958, went_A=0.3296]; sim_n10_d0.2_shift_rc_r4 [went_P=0.1755, went_A=0.1768]; sim_n25_d0.1_shift_rc_r0 [went_P=0.1189, went_A=0.1194]; sim_n25_d0.1_shift_rc_r1 [went_P=0.1290, went_A=0.1315]; sim_n25_d0.1_shift_rc_r2 [went_P=0.1403, went_A=0.1411]; sim_n50_d0.1_shift_r0 [went_P=0.1244, went_A=0.1252]; sim_n50_d0.1_shift_r1 [went_P=0.1280, went_A=0.1290]; sim_n50_d0.1_shift_rc_r0 [went_P=0.1415, went_A=0.1428]; emp_suina_shift_partial_r4 [went_P=0.1297, went_A=0.1305]; emp_mammals22_shift_r0 [went_P=0.1958, went_A=0.2111]; emp_mammals22_shift_rc_r0 [went_P=0.1952, went_A=0.1959]; emp_mammals22_shift_rc_r2 [went_P=0.1952, went_A=0.1959]; emp_mammalia_shift_r0 [went_P=0.1839, went_A=0.1979]
- **circuclust (id 0.3) vs anvi'o**: C3 wins 67 ({'entropy': 28, 'failure': 39}), A wins 1 ({'entropy': 1}), ties 74 (by kind/mode {'sim R': 20, 'sim R+RC': 12, 'emp R': 20, 'emp R+RC': 19, 'emp R+PI': 3}); max |entropy diff| among ties 0.00045; missing 0
  - by kind/mode: {'emp R': {'tie': 20, 'a_wins': 9, 'b_wins': 1}, 'emp R+PI': {'tie': 3, 'a_wins': 2}, 'emp R+RC': {'tie': 19, 'a_wins': 8}, 'sim R': {'a_wins': 25, 'tie': 20}, 'sim R+RC': {'tie': 12, 'a_wins': 23}}
  - cases won by A: emp_haplorrhini_shift_r0 [entropy: went_C3=0.1410, went_A=0.1404]
  - cases won by C3 because anvi'o failed: 39
  - cases won by C3 on entropy: sim_n10_d0.02_shift_r0 [went_C3=0.0363, went_A=0.0374]; sim_n10_d0.1_shift_r0 [went_C3=0.1236, went_A=0.1246]; sim_n10_d0.1_shift_r1 [went_C3=0.1154, went_A=0.1172]; sim_n10_d0.2_shift_r1 [went_C3=0.2011, went_A=0.2040]; sim_n10_d0.2_shift_r2 [went_C3=0.1749, went_A=0.1776]; sim_n10_d0.2_shift_r3 [went_C3=0.1846, went_A=0.1865]; sim_n10_d0.2_shift_r4 [went_C3=0.1888, went_A=0.1913]; sim_n10_d0.1_shift_rc_r0 [went_C3=0.1242, went_A=0.1249]; sim_n10_d0.1_shift_rc_r2 [went_C3=0.1343, went_A=0.1350]; sim_n10_d0.1_shift_rc_r4 [went_C3=0.1231, went_A=0.1243]; sim_n10_d0.2_shift_rc_r0 [went_C3=0.1902, went_A=0.1913]; sim_n10_d0.2_shift_rc_r1 [went_C3=0.1894, went_A=0.1925]; sim_n10_d0.2_shift_rc_r2 [went_C3=0.2024, went_A=0.2062]; sim_n10_d0.2_shift_rc_r3 [went_C3=0.1962, went_A=0.3296]; sim_n10_d0.2_shift_rc_r4 [went_C3=0.1754, went_A=0.1768]; sim_n25_d0.1_shift_rc_r0 [went_C3=0.1188, went_A=0.1194]; sim_n25_d0.1_shift_rc_r1 [went_C3=0.1292, went_A=0.1315]; sim_n25_d0.1_shift_rc_r2 [went_C3=0.1403, went_A=0.1411]; sim_n50_d0.1_shift_r0 [went_C3=0.1244, went_A=0.1252]; sim_n50_d0.1_shift_r1 [went_C3=0.1281, went_A=0.1290]; sim_n50_d0.1_shift_rc_r0 [went_C3=0.1419, went_A=0.1428]; sim_n50_d0.1_shift_rc_r1 [went_C3=0.1064, went_A=0.1069]; emp_suina_shift_partial_r1 [went_C3=0.1889, went_A=0.1903]; emp_suina_shift_partial_r4 [went_C3=0.1297, went_A=0.1305]; emp_mammals22_shift_r0 [went_C3=0.1957, went_A=0.2111]; emp_mammals22_shift_rc_r2 [went_C3=0.1953, went_A=0.1959]; emp_mammals22_shift_rc_r3 [went_C3=0.1953, went_A=0.1959]; emp_mammalia_shift_r0 [went_C3=0.1870, went_A=0.1979]
- **anvi'o vs MARS**: A wins 54 ({'orientation': 52, 'entropy': 2}), M wins 50 ({'entropy': 11, 'failure': 39}), ties 38 (by kind/mode {'sim R': 20, 'emp R': 18}); max |entropy diff| among ties 0.00048; missing 0
  - by kind/mode: {'emp R': {'tie': 18, 'b_wins': 9, 'a_wins': 3}, 'emp R+PI': {'a_wins': 5}, 'emp R+RC': {'a_wins': 21, 'b_wins': 6}, 'sim R': {'b_wins': 25, 'tie': 20}, 'sim R+RC': {'a_wins': 25, 'b_wins': 10}}
  - cases won by M: sim_n10_d0.02_shift_r0 [entropy: went_A=0.0374, went_M=0.0363]; sim_n10_d0.1_shift_r0 [entropy: went_A=0.1246, went_M=0.1236]; sim_n10_d0.1_shift_r1 [entropy: went_A=0.1172, went_M=0.1154]; sim_n10_d0.2_shift_r0 [failure: ]; sim_n10_d0.2_shift_r1 [entropy: went_A=0.2040, went_M=0.2011]; sim_n10_d0.2_shift_r2 [entropy: went_A=0.1776, went_M=0.1749]; sim_n10_d0.2_shift_r3 [entropy: went_A=0.1865, went_M=0.1847]; sim_n10_d0.2_shift_r4 [entropy: went_A=0.1913, went_M=0.1888]; sim_n10_d0.3_shift_r0 [failure: ]; sim_n10_d0.3_shift_r1 [failure: ]; sim_n10_d0.3_shift_r2 [failure: ]; sim_n10_d0.3_shift_r3 [failure: ]; sim_n10_d0.3_shift_r4 [failure: ]; sim_n10_d0.4_shift_r0 [failure: ]; sim_n10_d0.4_shift_r1 [failure: ]; sim_n10_d0.4_shift_r2 [failure: ]; sim_n10_d0.4_shift_r3 [failure: ]; sim_n10_d0.4_shift_r4 [failure: ]; sim_n10_d0.3_shift_rc_r0 [failure: ]; sim_n10_d0.3_shift_rc_r1 [failure: ]; sim_n10_d0.3_shift_rc_r2 [failure: ]; sim_n10_d0.3_shift_rc_r3 [failure: ]; sim_n10_d0.3_shift_rc_r4 [failure: ]; sim_n10_d0.4_shift_rc_r0 [failure: ]; sim_n10_d0.4_shift_rc_r1 [failure: ]; sim_n10_d0.4_shift_rc_r2 [failure: ]; sim_n10_d0.4_shift_rc_r3 [failure: ]; sim_n10_d0.4_shift_rc_r4 [failure: ]; sim_n25_d0.3_shift_r0 [failure: ]; sim_n25_d0.3_shift_r1 [failure: ]; sim_n25_d0.3_shift_r2 [failure: ]; sim_n50_d0.1_shift_r0 [entropy: went_A=0.1252, went_M=0.1244]; sim_n50_d0.1_shift_r1 [entropy: went_A=0.1290, went_M=0.1281]; sim_n50_d0.3_shift_r0 [failure: ]; sim_n50_d0.3_shift_r1 [failure: ]; emp_animals10_shift_r0 [failure: ]; emp_animals10_shift_r1 [failure: ]; emp_animals10_shift_r2 [failure: ]; emp_animals10_shift_r3 [failure: ]; emp_animals10_shift_r4 [failure: ]; emp_animals10_shift_rc_r0 [failure: ]; emp_animals10_shift_rc_r1 [failure: ]; emp_animals10_shift_rc_r2 [failure: ]; emp_animals10_shift_rc_r3 [failure: ]; emp_animals10_shift_rc_r4 [failure: ]; emp_mammals22_shift_r0 [entropy: went_A=0.2111, went_M=0.1958]; emp_mammals22_shift_r3 [entropy: went_A=0.1959, went_M=0.1953]; emp_tetrapoda_shift_r0 [failure: ]; emp_sarcopterygii_shift_r0 [failure: ]; emp_sarcopterygii_shift_rc_r0 [failure: ]
  - cases won by A on entropy: emp_eutheria_shift_r0 [went_A=0.1486, went_M=0.1545]; emp_haplorrhini_shift_r0 [went_A=0.1404, went_M=0.1410]

## 2. Per-group means (see tables/tab_summary.tex etc.)

| group | reps | orient P/C/C3/M/A | went P/C/C3/M/A/in | SP P/C/C3/M/A/in | serr P/C/C3/M/A | wall P/C/C3/M/A | RSS MB P/C/C3/M/A | failed P/C/C3/M/A |
|---|---|---|---|---|---|---|---|---|
(means over completed runs; wall and RSS include failed runs, as in numbers.json 'wall_s'/'max_rss_mb')
| sim n=10 d=0.02 R | 5 | 1.000/1.000/1.000/1.000/1.000 | 0.031/0.031/0.031/0.031/0.031/0.326 | 0.9992/0.9992/0.9992/0.9992/0.9991/0.7050 | 0.0/0.0/0.0/0.0/1.0 | 0.6/2.8/2.8/126.3/4.6 | 26/126/139/1076/353 | 0/0/0/0/0 |
| sim n=10 d=0.05 R | 5 | 1.000/1.000/1.000/1.000/1.000 | 0.069/0.069/0.069/0.069/0.070/0.347 | 0.9975/0.9975/0.9975/0.9975/0.9974/0.6886 | 0.0/0.0/0.0/0.0/0.7 | 0.7/2.8/2.9/135.8/4.7 | 27/141/135/1090/380 | 0/0/0/0/0 |
| sim n=10 d=0.1 R | 5 | 1.000/1.000/1.000/1.000/1.000 | 0.110/0.110/0.110/0.110/0.111/0.362 | 0.9941/0.9942/0.9942/0.9942/0.9936/0.6914 | 0.0/0.0/0.0/0.7/6.8 | 0.9/4.2/4.3/131.0/4.5 | 28/157/165/1113/364 | 0/0/0/0/0 |
| sim n=10 d=0.2 R | 5 | 1.000/1.000/1.000/1.000/1.000 | 0.187/0.187/0.187/0.187/0.190/0.367 | 0.9812/0.9812/0.9812/0.9812/0.9794/0.7289 | 0.0/0.0/0.0/0.1/32.2 | 1.0/2.4/2.6/138.6/3.9 | 30/145/139/1172/350 | 0/0/0/0/1 |
| sim n=10 d=0.3 R | 5 | 1.000/1.000/1.000/1.000/-- | 0.220/0.220/0.220/0.220/--/0.383 | 0.9641/0.9642/0.9642/0.9641/--/0.6872 | 0.0/0.0/0.0/0.0/-- | 1.0/2.5/2.5/139.6/1.9 | 30/173/172/1196/362 | 0/0/0/0/5 |
| sim n=10 d=0.4 R | 5 | 1.000/1.000/1.000/1.000/-- | 0.279/0.279/0.279/0.279/--/0.415 | 0.9412/0.9411/0.9411/0.9412/--/0.6486 | 0.0/1.7/1.7/1.1/-- | 1.1/3.2/3.3/147.9/2.0 | 32/225/228/1262/365 | 0/0/0/0/5 |
| sim n=10 d=0.02 R+RC | 5 | 1.000/1.000/1.000/0.640/1.000 | 0.031/0.031/0.031/0.353/0.031/0.406 | 0.9992/0.9992/0.9992/0.4295/0.9992/0.3522 | 0.0/0.0/0.0/1778.8/0.1 | 0.6/2.1/2.2/153.7/5.0 | 26/125/125/1493/352 | 0/0/0/0/0 |
| sim n=10 d=0.05 R+RC | 5 | 1.000/1.000/1.000/0.600/1.000 | 0.060/0.060/0.060/0.366/0.060/0.411 | 0.9980/0.9979/0.9979/0.4212/0.9979/0.3426 | 0.0/0.0/0.0/1570.5/0.7 | 0.7/4.3/4.3/147.9/5.1 | 26/205/202/1378/361 | 0/0/0/0/0 |
| sim n=10 d=0.1 R+RC | 5 | 1.000/1.000/1.000/0.680/1.000 | 0.114/0.114/0.114/0.355/0.115/0.414 | 0.9938/0.9938/0.9938/0.5448/0.9933/0.4188 | 0.0/0.0/0.0/543.8/4.9 | 0.9/2.9/3.0/150.7/4.9 | 28/147/147/1474/360 | 0/0/0/0/0 |
| sim n=10 d=0.2 R+RC | 5 | 1.000/1.000/1.000/0.600/1.000 | 0.191/0.191/0.191/0.414/0.219/0.440 | 0.9819/0.9818/0.9818/0.4143/0.9613/0.3478 | 0.0/0.4/0.4/1975.6/204.3 | 1.0/2.8/2.7/156.4/5.0 | 30/193/196/1556/364 | 0/0/0/0/0 |
| sim n=10 d=0.3 R+RC | 5 | 1.000/1.000/1.000/0.620/-- | 0.246/0.246/0.246/0.425/--/0.454 | 0.9621/0.9622/0.9622/0.4552/--/0.3385 | 0.6/0.2/0.2/1136.6/-- | 1.1/1.5/1.5/157.0/2.0 | 31/79/79/1424/350 | 0/0/0/0/5 |
| sim n=10 d=0.4 R+RC | 5 | 1.000/1.000/1.000/0.660/-- | 0.267/0.267/0.267/0.437/--/0.461 | 0.9474/0.9475/0.9475/0.4471/--/0.3288 | 0.0/0.1/0.1/1173.5/-- | 1.1/3.0/3.0/164.5/2.0 | 32/203/203/1467/352 | 0/0/0/0/5 |
| sim n=25 d=0.02 R | 3 | 1.000/1.000/1.000/1.000/1.000 | 0.034/0.034/0.034/0.034/0.034/0.340 | 0.9991/0.9991/0.9991/0.9991/0.9991/0.7016 | 0.0/0.0/0.0/0.0/0.0 | 1.1/2.0/1.9/452.4/8.0 | 35/133/132/1083/343 | 0/0/0/0/0 |
| sim n=25 d=0.1 R | 3 | 1.000/1.000/1.000/1.000/1.000 | 0.120/0.120/0.120/0.120/0.120/0.362 | 0.9943/0.9943/0.9943/0.9943/0.9941/0.7005 | 0.0/0.0/0.0/0.0/2.3 | 1.6/4.0/4.1/440.0/9.2 | 40/207/244/1155/346 | 0/0/0/0/0 |
| sim n=25 d=0.3 R | 3 | 1.000/1.000/1.000/1.000/-- | 0.254/0.254/0.254/0.254/--/0.396 | 0.9625/0.9624/0.9624/0.9626/--/0.6784 | 0.0/2.3/2.3/0.0/-- | 2.3/3.6/3.6/485.6/2.0 | 43/184/187/1316/350 | 0/0/0/0/3 |
| sim n=25 d=0.1 R+RC | 3 | 1.000/1.000/1.000/0.600/1.000 | 0.129/0.129/0.129/0.397/0.131/0.432 | 0.9931/0.9934/0.9934/0.4330/0.9924/0.3616 | 0.0/0.0/0.0/2720.8/10.5 | 1.6/3.7/3.8/499.6/10.4 | 40/279/273/1767/355 | 0/0/0/0/0 |
| sim n=50 d=0.02 R | 2 | 1.000/1.000/1.000/1.000/1.000 | 0.034/0.034/0.034/0.034/0.034/0.352 | 0.9993/0.9993/0.9993/0.9993/0.9993/0.6797 | 0.0/0.0/0.0/0.0/0.0 | 2.2/7.0/6.5/1134.7/15.7 | 51/402/402/1097/371 | 0/0/0/0/0 |
| sim n=50 d=0.1 R | 2 | 1.000/1.000/1.000/1.000/1.000 | 0.126/0.126/0.126/0.126/0.127/0.369 | 0.9939/0.9939/0.9939/0.9939/0.9931/0.6566 | 0.0/0.0/0.0/0.0/8.9 | 2.9/14.9/15.3/1213.7/14.8 | 57/907/993/1219/358 | 0/0/0/0/0 |
| sim n=50 d=0.3 R | 2 | 1.000/1.000/1.000/1.000/-- | 0.243/0.243/0.243/0.243/--/0.377 | 0.9649/0.9648/0.9648/0.9649/--/0.6367 | 0.0/1.4/1.4/0.0/-- | 4.3/7.2/7.4/1318.1/2.1 | 62/420/413/1494/376 | 0/0/0/0/2 |
| sim n=50 d=0.1 R+RC | 2 | 1.000/1.000/1.000/0.550/1.000 | 0.124/0.124/0.124/0.405/0.125/0.420 | 0.9942/0.9939/0.9939/0.4201/0.9933/0.3563 | 0.0/0.0/0.0/1693.9/6.6 | 2.6/5.2/5.2/1257.5/19.6 | 56/226/235/1929/361 | 0/0/0/0/0 |
| Suina R | 5 | 1.000/1.000/1.000/1.000/1.000 | 0.040/0.040/0.040/0.040/0.040/0.288 | --/--/--/--/--/-- | --/--/--/--/-- | 0.5/2.8/2.8/99.3/4.3 | 24/202/202/1081/367 | 0/0/0/0/0 |
| Suina R+RC | 5 | 1.000/1.000/1.000/0.700/1.000 | 0.040/0.040/0.040/0.335/0.040/0.360 | --/--/--/--/--/-- | --/--/--/--/-- | 0.6/2.9/2.8/126.1/4.7 | 25/202/202/1507/348 | 0/0/0/0/0 |
| Suina R+PI | 5 | 1.000/1.000/1.000/0.675/1.000 | 0.147/0.146/0.146/0.359/0.147/0.358 | --/--/--/--/--/-- | --/--/--/--/-- | 0.8/2.8/2.8/132.4/4.8 | 34/174/174/1650/351 | 0/0/0/0/0 |
| Apes6 R | 5 | 1.000/1.000/1.000/1.000/1.000 | 0.077/0.077/0.077/0.077/0.077/0.325 | --/--/--/--/--/-- | --/--/--/--/-- | 0.5/6.1/6.1/67.8/3.3 | 24/281/317/1066/389 | 0/0/0/0/0 |
| Apes6 R+RC | 5 | 1.000/1.000/1.000/0.733/1.000 | 0.077/0.077/0.077/0.292/0.077/0.372 | --/--/--/--/--/-- | --/--/--/--/-- | 0.5/6.2/6.0/75.8/3.6 | 24/321/330/1274/351 | 0/0/0/0/0 |
| Animals10 R | 5 | 1.000/1.000/1.000/0.900/-- | 0.310/0.310/0.310/0.399/--/0.455 | --/--/--/--/--/-- | --/--/--/--/-- | 1.3/7.1/7.2/176.4/1.9 | 33/471/471/1424/359 | 0/0/0/0/5 |
| Animals10 R+RC | 5 | 1.000/1.000/1.000/0.620/-- | 0.310/0.311/0.311/0.473/--/0.478 | --/--/--/--/--/-- | --/--/--/--/-- | 1.3/6.9/6.8/167.1/1.9 | 34/437/437/1645/367 | 0/0/0/0/5 |
| Hominoidea R | 5 | 1.000/1.000/1.000/1.000/1.000 | 0.106/0.106/0.106/0.106/0.106/0.325 | --/--/--/--/--/-- | --/--/--/--/-- | 1.3/6.8/6.7/297.4/6.6 | 35/1023/983/1067/357 | 0/0/0/0/0 |
| Hominoidea R+RC | 5 | 1.000/1.000/1.000/0.678/1.000 | 0.106/0.106/0.106/0.309/0.106/0.344 | --/--/--/--/--/-- | --/--/--/--/-- | 1.3/6.7/6.7/372.2/7.2 | 35/1032/976/1611/360 | 0/0/0/0/0 |
| Mammals22 R | 5 | 1.000/1.000/1.000/1.000/1.000 | 0.196/0.196/0.196/0.196/0.199/0.329 | --/--/--/--/--/-- | --/--/--/--/-- | 2.2/10.4/10.4/443.2/7.6 | 43/1253/1263/1157/363 | 0/0/0/0/0 |
| Mammals22 R+RC | 5 | 1.000/1.000/1.000/0.618/1.000 | 0.196/0.196/0.196/0.356/0.196/0.363 | --/--/--/--/--/-- | --/--/--/--/-- | 2.2/10.9/10.8/514.9/8.8 | 43/1247/1240/1615/358 | 0/0/0/0/0 |
| Mammalia R | 1 | 1.000/1.000/1.000/0.973/1.000 | 0.184/0.187/0.187/0.252/0.198/0.271 | --/--/--/--/--/-- | --/--/--/--/-- | 12.1/41.8/42.4/5939.9/47.9 | 125/1930/1710/1834/378 | 0/0/0/0/0 |
| Eutheria R | 1 | 1.000/1.000/1.000/1.000/1.000 | 0.149/0.148/0.148/0.155/0.149/0.227 | --/--/--/--/--/-- | --/--/--/--/-- | 11.1/38.7/39.0/5898.0/29.8 | 129/1111/1398/1823/360 | 0/0/0/0/0 |
| Eutheria R+RC | 1 | 1.000/1.000/1.000/0.513/1.000 | 0.149/0.149/0.149/0.250/0.148/0.245 | --/--/--/--/--/-- | --/--/--/--/-- | 11.8/40.7/41.4/6382.8/42.0 | 129/1193/1254/2093/350 | 0/0/0/0/0 |
| Tetrapoda R | 1 | 1.000/1.000/1.000/1.000/-- | 0.179/0.186/0.176/0.185/--/0.224 | --/--/--/--/--/-- | --/--/--/--/-- | 20.3/124.7/124.0/8317.9/2.1 | 243/2463/2810/2260/380 | 0/0/0/0/1 |
| Haplorrhini R | 1 | 1.000/1.000/1.000/1.000/1.000 | 0.141/0.141/0.141/0.141/0.140/0.268 | --/--/--/--/--/-- | --/--/--/--/-- | 8.4/42.5/44.1/5160.0/39.6 | 126/1474/1431/1260/377 | 0/0/0/0/0 |
| Sarcopterygii R | 1 | 1.000/1.000/1.000/0.985/-- | 0.176/0.208/0.175/0.197/--/0.200 | --/--/--/--/--/-- | --/--/--/--/-- | 21.7/121.7/122.8/10960.8/2.3 | 295/2597/2362/2588/374 | 0/0/0/0/1 |
| Sarcopterygii R+RC | 1 | 1.000/0.949/1.000/0.500/-- | 0.179/0.215/0.176/0.220/--/0.205 | --/--/--/--/--/-- | --/--/--/--/-- | 21.2/118.4/116.8/9772.8/2.2 | 256/2432/2485/2920/342 | 0/0/0/0/1 |

## 3. Orientation

- **Pandia**: cases with orient_acc < 1: 0 of 142 {}; misoriented sequences 0 of 2850; min orient_acc 1.000
  - output strand differs from input strand for 519 of 2850 sequences
  - orient_acc range by kind/mode: {'emp R': [1.0, 1.0], 'emp R+PI': [1.0, 1.0], 'emp R+RC': [1.0, 1.0], 'sim R': [1.0, 1.0], 'sim R+RC': [1.0, 1.0]}
- **circuclust (id 0.5)**: cases with orient_acc < 1: 1 of 142 {'emp R+RC': 1}; misoriented sequences 7 of 2850; min orient_acc 0.949
  - output strand differs from input strand for 639 of 2850 sequences
  - orient_acc range by kind/mode: {'emp R': [1.0, 1.0], 'emp R+PI': [1.0, 1.0], 'emp R+RC': [0.949, 1.0], 'sim R': [1.0, 1.0], 'sim R+RC': [1.0, 1.0]}
  - cases: emp_sarcopterygii_shift_rc_r0 (7/136)
- **circuclust (id 0.3)**: cases with orient_acc < 1: 0 of 142 {}; misoriented sequences 0 of 2850; min orient_acc 1.000
  - output strand differs from input strand for 640 of 2850 sequences
  - orient_acc range by kind/mode: {'emp R': [1.0, 1.0], 'emp R+PI': [1.0, 1.0], 'emp R+RC': [1.0, 1.0], 'sim R': [1.0, 1.0], 'sim R+RC': [1.0, 1.0]}
- **MARS**: cases with orient_acc < 1: 74 of 142 {'sim R+RC': 35, 'emp R+RC': 27, 'emp R+PI': 5, 'emp R': 7}; misoriented sequences 442 of 2850; min orient_acc 0.500
  - output strand differs from input strand for 0 of 2850 sequences
  - orient_acc range by kind/mode: {'emp R': [0.9, 1.0], 'emp R+PI': [0.625, 0.75], 'emp R+RC': [0.5, 0.833], 'sim R': [1.0, 1.0], 'sim R+RC': [0.5, 0.9]}
- **anvi'o**: cases with orient_acc < 1: 0 of 103 {}; misoriented sequences 0 of 1970; min orient_acc 1.000; failed runs 39 (not correctly oriented incl. failed: 39)
  - output strand differs from input strand for 502 of 1970 sequences
  - orient_acc range by kind/mode: {'emp R': [1.0, 1.0], 'emp R+PI': [1.0, 1.0], 'emp R+RC': [1.0, 1.0], 'sim R': [1.0, 1.0], 'sim R+RC': [1.0, 1.0]}
- **raw input**: cases with orient_acc < 1: 74 of 142 {'sim R+RC': 35, 'emp R+RC': 27, 'emp R+PI': 5, 'emp R': 7}; misoriented sequences 442 of 2850; min orient_acc 0.500
- **circuclust (id 0.5) clusters**: 142 cases read; 3 with > 1 cluster (max 2); sequences outside the largest cluster 34; misoriented 7, of which outside the largest cluster 7; misoriented with a single cluster: []
  - emp_tetrapoda_shift_r0: clusters [103, 20], outside largest 20, misoriented 0 (outside largest 0), orient 1.000, entropy 0.1859 (P 0.1786, input 0.2238)
  - emp_sarcopterygii_shift_r0: clusters [129, 7], outside largest 7, misoriented 0 (outside largest 0), orient 1.000, entropy 0.2081 (P 0.1758, input 0.2002)
  - emp_sarcopterygii_shift_rc_r0: clusters [129, 7], outside largest 7, misoriented 7 (outside largest 7), orient 0.949, entropy 0.2151 (P 0.1786, input 0.2046)
- **circuclust (id 0.3) clusters**: 142 cases read; 0 with > 1 cluster (max 1); sequences outside the largest cluster 0; misoriented 0, of which outside the largest cluster 0; misoriented with a single cluster: []

## 4. Start accuracy (simulated cases; start error over correctly oriented sequences)

- **Pandia**: 80 cases; per-case mean start error min 0.00, median 0.00, max 3.00; cases at 0: 79, <=1: 79, <=5: 80; all sequences within 10 columns in 80 cases; fraction of sequences within 10: 1.0000, within 100: 1.0000
  - by mode: {'R': {'cases': 45, 'mean_of_case_means': 0.0, 'max_case_mean': 0.0, 'frac_within10': 1.0}, 'R+RC': {'cases': 35, 'mean_of_case_means': 0.086, 'max_case_mean': 3.0, 'frac_within10': 1.0}}
  - worst: sim_n10_d0.3_shift_rc_r2 (mean 3.0, w10 1.00); sim_n10_d0.02_shift_r0 (mean 0.0, w10 1.00); sim_n10_d0.02_shift_r1 (mean 0.0, w10 1.00); sim_n10_d0.02_shift_r2 (mean 0.0, w10 1.00)
- **circuclust (id 0.5)**: 80 cases; per-case mean start error min 0.00, median 0.00, max 6.60; cases at 0: 67, <=1: 75, <=5: 78; all sequences within 10 columns in 76 cases; fraction of sequences within 10: 0.9908, within 100: 1.0000
  - by mode: {'R': {'cases': 45, 'mean_of_case_means': 0.413, 'max_case_mean': 6.6, 'frac_within10': 0.987}, 'R+RC': {'cases': 35, 'mean_of_case_means': 0.1, 'max_case_mean': 2.0, 'frac_within10': 0.998}}
  - worst: sim_n25_d0.3_shift_r1 (mean 6.6, w10 0.68); sim_n10_d0.4_shift_r0 (mean 5.4, w10 0.90); sim_n50_d0.3_shift_r0 (mean 2.9, w10 0.96); sim_n10_d0.2_shift_rc_r2 (mean 2.0, w10 0.90)
- **circuclust (id 0.3)**: 80 cases; per-case mean start error min 0.00, median 0.00, max 6.60; cases at 0: 67, <=1: 75, <=5: 78; all sequences within 10 columns in 76 cases; fraction of sequences within 10: 0.9908, within 100: 1.0000
  - by mode: {'R': {'cases': 45, 'mean_of_case_means': 0.413, 'max_case_mean': 6.6, 'frac_within10': 0.987}, 'R+RC': {'cases': 35, 'mean_of_case_means': 0.1, 'max_case_mean': 2.0, 'frac_within10': 0.998}}
  - worst: sim_n25_d0.3_shift_r1 (mean 6.6, w10 0.68); sim_n10_d0.4_shift_r0 (mean 5.4, w10 0.90); sim_n50_d0.3_shift_r0 (mean 2.9, w10 0.96); sim_n10_d0.2_shift_rc_r2 (mean 2.0, w10 0.90)
- **MARS**: 80 cases; per-case mean start error min 0.00, median 0.00, max 3971.83; cases at 0: 45, <=1: 54, <=5: 55; all sequences within 10 columns in 43 cases; fraction of sequences within 10: 0.7700, within 100: 0.7731
  - by mode: {'R': {'cases': 45, 'mean_of_case_means': 0.223, 'max_case_mean': 5.4, 'frac_within10': 0.998}, 'R+RC': {'cases': 35, 'mean_of_case_means': 1498.407, 'max_case_mean': 3971.833, 'frac_within10': 0.375}}
  - worst: sim_n10_d0.05_shift_rc_r4 (mean 3971.8, w10 0.30); sim_n10_d0.4_shift_rc_r0 (mean 3924.0, w10 0.10); sim_n25_d0.1_shift_rc_r2 (mean 3842.3, w10 0.16); sim_n10_d0.2_shift_rc_r3 (mean 3728.9, w10 0.20)
- **anvi'o**: 54 cases; per-case mean start error min 0.00, median 2.10, max 910.70; cases at 0: 14, <=1: 24, <=5: 34; all sequences within 10 columns in 28 cases; fraction of sequences within 10: 0.8503, within 100: 0.9880
  - by mode: {'R': {'cases': 29, 'mean_of_case_means': 6.763, 'max_case_mean': 38.8, 'frac_within10': 0.88}, 'R+RC': {'cases': 25, 'mean_of_case_means': 43.792, 'max_case_mean': 910.7, 'frac_within10': 0.808}}
  - worst: sim_n10_d0.2_shift_rc_r3 (mean 910.7, w10 0.50); sim_n10_d0.2_shift_rc_r1 (mean 41.4, w10 0.20); sim_n10_d0.2_shift_rc_r2 (mean 40.3, w10 0.70); sim_n10_d0.2_shift_r1 (mean 38.8, w10 0.30)

## 5. SP (simulated), pandia vs each tool

- **vs circuclust (id 0.5)**: P higher 25 {'R': 9, 'R+RC': 16}, lower 25 {'R': 12, 'R+RC': 13}, equal 30; max P higher ['sim_n50_d0.1_shift_rc_r0', 0.00044] (R only: ['sim_n25_d0.3_shift_r1', 0.00035]); max P lower ['sim_n10_d0.4_shift_rc_r1', 0.00097]; mean diff -0.0000; tool SP range by mode {'R': [0.92, 0.999], 'R+RC': [0.937, 0.999]}
- **vs circuclust (id 0.3)**: P higher 25 {'R': 9, 'R+RC': 16}, lower 25 {'R': 12, 'R+RC': 13}, equal 30; max P higher ['sim_n50_d0.1_shift_rc_r0', 0.00044] (R only: ['sim_n25_d0.3_shift_r1', 0.00035]); max P lower ['sim_n10_d0.4_shift_rc_r1', 0.00097]; mean diff -0.0000; tool SP range by mode {'R': [0.92, 0.999], 'R+RC': [0.937, 0.999]}
- **vs MARS**: P higher 44 {'R': 9, 'R+RC': 35}, lower 16 {'R': 16}, equal 20; max P higher ['sim_n10_d0.05_shift_rc_r4', 0.62477] (R only: ['sim_n10_d0.3_shift_r0', 0.00018]); max P lower ['sim_n10_d0.3_shift_r1', 0.00025]; mean diff 0.2335; tool SP range by mode {'R': [0.92, 0.999], 'R+RC': [0.324, 0.794]}
- **vs anvi'o**: P higher 41 {'R': 20, 'R+RC': 21}, lower 3 {'R': 1, 'R+RC': 2}, equal 10; max P higher ['sim_n10_d0.2_shift_rc_r3', 0.09254] (R only: ['sim_n10_d0.2_shift_r1', 0.00304]); max P lower ['sim_n10_d0.02_shift_rc_r1', 0.00037]; mean diff 0.0023; tool SP range by mode {'R': [0.975, 0.999], 'R+RC': [0.889, 0.999]}
- pandia SP range by mode: {'R': [0.9204, 0.9995], 'R+RC': [0.9374, 0.9995]}

## 6. Output aligns worse than the raw input (higher wentropy)

- **Pandia**: 0 cases (beyond 5e-4: 0) {}
- **circuclust (id 0.5)**: 2 cases (beyond 5e-4: 2) {'emp R': 1, 'emp R+RC': 1}
  - emp_sarcopterygii_shift_r0: 0.2081 vs input 0.2002 (orient 1.000)
  - emp_sarcopterygii_shift_rc_r0: 0.2151 vs input 0.2046 (orient 0.949)
- **circuclust (id 0.3)**: 0 cases (beyond 5e-4: 0) {}
- **MARS**: 12 cases (beyond 5e-4: 12) {'sim R+RC': 3, 'emp R+RC': 6, 'emp R+PI': 3}
  - sim_n10_d0.02_shift_rc_r1: 0.4024 vs input 0.3721 (orient 0.700)
  - sim_n10_d0.2_shift_rc_r3: 0.4371 vs input 0.4299 (orient 0.700)
  - sim_n10_d0.4_shift_rc_r0: 0.4647 vs input 0.4579 (orient 0.600)
  - emp_suina_shift_rc_r0: 0.3605 vs input 0.3586 (orient 0.750)
  - emp_suina_shift_rc_r3: 0.3616 vs input 0.3536 (orient 0.625)
  - emp_suina_shift_partial_r0: 0.3754 vs input 0.3624 (orient 0.750)
  - emp_suina_shift_partial_r1: 0.3548 vs input 0.3530 (orient 0.625)
  - emp_suina_shift_partial_r3: 0.3749 vs input 0.3410 (orient 0.625)
  - emp_animals10_shift_rc_r2: 0.4938 vs input 0.4784 (orient 0.500)
  - emp_mammals22_shift_rc_r2: 0.3734 vs input 0.3606 (orient 0.636)
  - emp_eutheria_shift_rc_r0: 0.2496 vs input 0.2454 (orient 0.513)
  - emp_sarcopterygii_shift_rc_r0: 0.2205 vs input 0.2046 (orient 0.500)
- **anvi'o**: 0 cases (beyond 5e-4: 0) {}

## 7. Run time and memory

Wall times come from separate passes on the same host: MARS in an earlier pass under a different concurrent load; circuclust and anvi'o two jobs x four threads each; Pandia (pandia_graph) one job at a time, four threads, MAFFT evaluation after all timed runs; ratios are indicative.

- **Pandia**: total wall 0.07 h, CPU 0.14 h
  - small (135 cases, n [6, 50]): wall 0.5-4.3 s (max sim_n50_d0.3_shift_r0); RSS 23-62 MB (max sim_n50_d0.3_shift_r0)
  - large (7 cases, n [111, 136]): wall 8.4-21.7 s (max emp_sarcopterygii_shift_r0); RSS 125-295 MB (max emp_sarcopterygii_shift_r0)
  - large sets wall s: {'emp_mammalia_shift_r0': 12.1, 'emp_eutheria_shift_r0': 11.1, 'emp_eutheria_shift_rc_r0': 11.8, 'emp_tetrapoda_shift_r0': 20.3, 'emp_haplorrhini_shift_r0': 8.4, 'emp_sarcopterygii_shift_r0': 21.7, 'emp_sarcopterygii_shift_rc_r0': 21.2}
  - large sets RSS MB: {'emp_mammalia_shift_r0': 125.0, 'emp_eutheria_shift_r0': 129.0, 'emp_eutheria_shift_rc_r0': 129.0, 'emp_tetrapoda_shift_r0': 243.0, 'emp_haplorrhini_shift_r0': 126.0, 'emp_sarcopterygii_shift_r0': 295.0, 'emp_sarcopterygii_shift_rc_r0': 256.0}
- **circuclust (id 0.5)**: total wall 0.32 h, CPU 0.67 h
  - small (135 cases, n [6, 50]): wall 0.9-25.0 s (max sim_n50_d0.1_shift_r0); RSS 44-1435 MB (max sim_n50_d0.1_shift_r0)
  - large (7 cases, n [111, 136]): wall 38.7-124.7 s (max emp_tetrapoda_shift_r0); RSS 1111-2597 MB (max emp_sarcopterygii_shift_r0)
  - large sets wall s: {'emp_mammalia_shift_r0': 41.8, 'emp_eutheria_shift_r0': 38.7, 'emp_eutheria_shift_rc_r0': 40.7, 'emp_tetrapoda_shift_r0': 124.7, 'emp_haplorrhini_shift_r0': 42.5, 'emp_sarcopterygii_shift_r0': 121.7, 'emp_sarcopterygii_shift_rc_r0': 118.4}
  - large sets RSS MB: {'emp_mammalia_shift_r0': 1930.0, 'emp_eutheria_shift_r0': 1111.0, 'emp_eutheria_shift_rc_r0': 1193.0, 'emp_tetrapoda_shift_r0': 2463.0, 'emp_haplorrhini_shift_r0': 1474.0, 'emp_sarcopterygii_shift_r0': 2597.0, 'emp_sarcopterygii_shift_rc_r0': 2432.0}
  - wall ratio circuclust/pandia: median 3.9, IQR 2.1-5.3, range 0.8 (sim_n25_d0.3_shift_r1) - 20.0 (sim_n10_d0.05_shift_rc_r0); by size class small: median 3.8 range 0.8-20.0, large: median 5.1 range 3.5-6.2
  - cases where circuclust is faster than pandia: 3 ['sim_n10_d0.3_shift_rc_r0', 'sim_n25_d0.3_shift_r1', 'sim_n50_d0.1_shift_rc_r0']; uses less memory: 0; RSS ratio median 8.4
- **circuclust (id 0.3)**: total wall 0.32 h, CPU 0.67 h
  - small (135 cases, n [6, 50]): wall 1.0-25.5 s (max sim_n50_d0.1_shift_r0); RSS 36-1598 MB (max sim_n50_d0.1_shift_r0)
  - large (7 cases, n [111, 136]): wall 39.0-124.0 s (max emp_tetrapoda_shift_r0); RSS 1254-2810 MB (max emp_tetrapoda_shift_r0)
  - large sets wall s: {'emp_mammalia_shift_r0': 42.4, 'emp_eutheria_shift_r0': 39.0, 'emp_eutheria_shift_rc_r0': 41.4, 'emp_tetrapoda_shift_r0': 124.0, 'emp_haplorrhini_shift_r0': 44.1, 'emp_sarcopterygii_shift_r0': 122.8, 'emp_sarcopterygii_shift_rc_r0': 116.8}
  - large sets RSS MB: {'emp_mammalia_shift_r0': 1710.0, 'emp_eutheria_shift_r0': 1398.0, 'emp_eutheria_shift_rc_r0': 1254.0, 'emp_tetrapoda_shift_r0': 2810.0, 'emp_haplorrhini_shift_r0': 1431.0, 'emp_sarcopterygii_shift_r0': 2362.0, 'emp_sarcopterygii_shift_rc_r0': 2485.0}
  - wall ratio circuclust_id03/pandia: median 3.9, IQR 2.1-5.4, range 0.8 (sim_n25_d0.3_shift_r1) - 20.3 (sim_n10_d0.05_shift_rc_r0); by size class small: median 3.8 range 0.8-20.3, large: median 5.2 range 3.5-6.1
  - cases where circuclust_id03 is faster than pandia: 2 ['sim_n25_d0.3_shift_r1', 'sim_n50_d0.1_shift_rc_r0']; uses less memory: 0; RSS ratio median 8.4
- **MARS**: total wall 24.73 h, CPU 31.94 h
  - small (135 cases, n [6, 50]): wall 66.0-1327.5 s (max sim_n50_d0.3_shift_r1); RSS 1066-2051 MB (max sim_n50_d0.1_shift_rc_r0)
  - large (7 cases, n [111, 136]): wall 5160.0-10960.8 s (max emp_sarcopterygii_shift_r0); RSS 1260-2920 MB (max emp_sarcopterygii_shift_rc_r0)
  - large sets wall s: {'emp_mammalia_shift_r0': 5939.9, 'emp_eutheria_shift_r0': 5898.0, 'emp_eutheria_shift_rc_r0': 6382.8, 'emp_tetrapoda_shift_r0': 8317.9, 'emp_haplorrhini_shift_r0': 5160.0, 'emp_sarcopterygii_shift_r0': 10960.8, 'emp_sarcopterygii_shift_rc_r0': 9772.8}
  - large sets RSS MB: {'emp_mammalia_shift_r0': 1834.0, 'emp_eutheria_shift_r0': 1823.0, 'emp_eutheria_shift_rc_r0': 2093.0, 'emp_tetrapoda_shift_r0': 2260.0, 'emp_haplorrhini_shift_r0': 1260.0, 'emp_sarcopterygii_shift_r0': 2588.0, 'emp_sarcopterygii_shift_rc_r0': 2920.0}
  - wall ratio mars/pandia: median 191.5, IQR 144.1-242.1, range 109.8 (sim_n10_d0.4_shift_r1) - 614.3 (emp_haplorrhini_shift_r0); by size class small: median 177.7 range 109.8-539.8, large: median 504.4 range 410.4-614.3
  - cases where mars is faster than pandia: 0 []; uses less memory: 0; RSS ratio median 41.4
- **anvi'o**: total wall 0.24 h, CPU 0.31 h
  - small (135 cases, n [6, 50]): wall 1.8-20.1 s (max sim_n50_d0.1_shift_rc_r1); RSS 334-521 MB (max sim_n10_d0.05_shift_r2)
  - large (7 cases, n [111, 136]): wall 2.1-47.9 s (max emp_mammalia_shift_r0); RSS 342-380 MB (max emp_tetrapoda_shift_r0)
  - completed runs only (103; 39 failed): total wall 0.22 h, CPU 0.28 h; small wall 3.2-20.1 s, RSS 334-521 MB; large wall 29.8-47.9 s, RSS 350-378 MB
  - completed runs only: wall ratio anvio/pandia median 6.0, IQR 4.8-7.3, range 2.7-9.4; RSS ratio median 12.4
  - large sets wall s: {'emp_mammalia_shift_r0': 47.9, 'emp_eutheria_shift_r0': 29.8, 'emp_eutheria_shift_rc_r0': 42.0, 'emp_tetrapoda_shift_r0': 2.1, 'emp_haplorrhini_shift_r0': 39.6, 'emp_sarcopterygii_shift_r0': 2.3, 'emp_sarcopterygii_shift_rc_r0': 2.2}
  - large sets RSS MB: {'emp_mammalia_shift_r0': 378.0, 'emp_eutheria_shift_r0': 360.0, 'emp_eutheria_shift_rc_r0': 350.0, 'emp_tetrapoda_shift_r0': 380.0, 'emp_haplorrhini_shift_r0': 377.0, 'emp_sarcopterygii_shift_r0': 374.0, 'emp_sarcopterygii_shift_rc_r0': 342.0}
  - wall ratio anvio/pandia: median 5.2, IQR 2.1-6.8, range 0.1 (emp_sarcopterygii_shift_r0) - 9.4 (sim_n10_d0.02_shift_rc_r1); by size class small: median 5.4 range 0.5-9.4, large: median 2.7 range 0.1-4.7
  - cases where anvio is faster than pandia: 8 ['emp_sarcopterygii_shift_r0', 'emp_sarcopterygii_shift_rc_r0', 'emp_tetrapoda_shift_r0', 'sim_n25_d0.3_shift_r0', 'sim_n25_d0.3_shift_r1', 'sim_n25_d0.3_shift_r2', 'sim_n50_d0.3_shift_r0', 'sim_n50_d0.3_shift_r1']; uses less memory: 0; RSS ratio median 11.4

## 8. pandia report flags

- start flags (orientation/start disagrees with k-mer evidence): 0 records in 0 cases []
- partial alignments: 53 records in 19 cases; max 6 per case (['emp_sarcopterygii_shift_r0', 'emp_sarcopterygii_shift_rc_r0'])
- components > 1: []; unplaced: 0 []
- sequences reverse-complemented by pandia (run.json n_flipped, summed): 519
- start snapping applied in 89 cases
- note types: {'partial alignment (#% aligned)': 53, 'possible partial inversion (# bp on the opposite strand of its closest relatives)': 33, 'start extrapolated over # bp (start region not shared)': 4}
- Suina R+PI: {'cases': 5, 'flagged': 23, 'truly_inverted': 21, 'true_positive': 21, 'false_positive': 2, 'missed': 0}
  - emp_suina_shift_partial_r0: flagged 4, truly inverted 4, TP 4, FP [], missed []
  - emp_suina_shift_partial_r1: flagged 7, truly inverted 6, TP 6, FP ['AP003428.1'], missed []
  - emp_suina_shift_partial_r2: flagged 3, truly inverted 3, TP 3, FP [], missed []
  - emp_suina_shift_partial_r3: flagged 6, truly inverted 5, TP 5, FP ['GU147934.1'], missed []
  - emp_suina_shift_partial_r4: flagged 3, truly inverted 3, TP 3, FP [], missed []
- inversion flags outside R+PI: [{'case': 'emp_animals10_shift_r0', 'records': ['NC_040161.1']}, {'case': 'emp_animals10_shift_r1', 'records': ['NC_040161.1']}, {'case': 'emp_animals10_shift_r2', 'records': ['NC_040161.1']}, {'case': 'emp_animals10_shift_r3', 'records': ['NC_040161.1']}, {'case': 'emp_animals10_shift_r4', 'records': ['NC_040161.1']}, {'case': 'emp_animals10_shift_rc_r0', 'records': ['NC_040161.1']}, {'case': 'emp_animals10_shift_rc_r1', 'records': ['NC_040161.1']}, {'case': 'emp_animals10_shift_rc_r2', 'records': ['NC_040161.1']}, {'case': 'emp_animals10_shift_rc_r3', 'records': ['NC_040161.1']}, {'case': 'emp_animals10_shift_rc_r4', 'records': ['NC_040161.1']}]
- Animals10 NC_040161.1 flagged as possible partial inversion in 10 of 10 cases

## 9. Pending blocks

### Scaling
- Pandia: n=10: 1.0 s, 29 MB, orient 1.000, SP 0.992; n=20: 1.4 s, 36 MB, orient 1.000, SP 0.995; n=40: 2.5 s, 51 MB, orient 1.000, SP 0.992; n=80: 4.7 s, 82 MB, orient 1.000, SP 0.992; n=160: 8.5 s, 137 MB, orient 1.000, SP 0.993; n=320: 17.9 s, 260 MB, orient 1.000, SP 0.991; n=640: 35.5 s, 515 MB, orient 1.000, SP 0.991
  - exponent all n 0.88, n<=160 0.79; RSS exponent 0.70; s/genome [0.05, 0.1]
- circuclust (id 0.5): n=10: 8.0 s, 321 MB, orient 1.000, SP 0.992; n=20: 8.4 s, 848 MB, orient 1.000, SP 0.995; n=40: 6.7 s, 481 MB, orient 1.000, SP 0.992; n=80: 8.2 s, 221 MB, orient 1.000, SP 0.992; n=160: 31.3 s, 1021 MB, orient 1.000, SP 0.993; n=320: 81.2 s, 1252 MB, orient 1.000, SP 0.991; n=640: 178.3 s, 1395 MB, orient 1.000, SP 0.991
  - exponent all n 0.79, n<=160 0.39; RSS exponent 0.31; s/genome [0.1, 0.8]
- circuclust (id 0.3): n=10: 8.2 s, 342 MB, orient 1.000, SP 0.992; n=20: 8.3 s, 856 MB, orient 1.000, SP 0.995; n=40: 6.7 s, 531 MB, orient 1.000, SP 0.992; n=80: 7.9 s, 315 MB, orient 1.000, SP 0.992; n=160: 30.6 s, 1018 MB, orient 1.000, SP 0.993; n=320: 80.9 s, 1163 MB, orient 1.000, SP 0.991; n=640: 174.8 s, 1357 MB, orient 1.000, SP 0.991
  - exponent all n 0.78, n<=160 0.37; RSS exponent 0.28; s/genome [0.1, 0.82]
- anvi'o: n=10: 4.9 s, 366 MB, orient 1.000, SP 0.992; n=20: 8.5 s, 359 MB, orient 1.000, SP 0.995; n=40: 14.7 s, 382 MB, orient 1.000, SP 0.992; n=80: 30.1 s, 360 MB, orient 1.000, SP 0.990; n=160: 56.0 s, 379 MB, orient 1.000, SP 0.992; n=320: 106.6 s, 383 MB, orient 1.000, SP 0.991; n=640: 211.2 s, 394 MB, orient 1.000, SP 0.990
  - exponent all n 0.91, n<=160 0.89; RSS exponent 0.02; s/genome [0.33, 0.49]
- MARS: n=10: 143.0 s, 1338 MB, orient 0.800, SP 0.639; n=20: 376.4 s, 1641 MB, orient 0.600, SP 0.427; n=40: 988.5 s, 1550 MB, orient 0.550, SP 0.427; n=80: 2355.0 s, 2022 MB, orient 0.512, SP 0.422; n=160: 6047.1 s, 1816 MB, orient 0.525, SP 0.439
  - exponent all n 1.34, n<=160 1.34; RSS exponent 0.12; s/genome [14.3, 37.79]
- wall ratios vs pandia: {'circuclust': {640: 5.0, 320: 4.5, 160: 3.7, 80: 1.7, 40: 2.7, 20: 6.1, 10: 7.8}, 'circuclust_id03': {640: 4.9, 320: 4.5, 160: 3.6, 80: 1.7, 40: 2.7, 20: 6.1, 10: 8.1}, 'anvio': {640: 5.9, 320: 6.0, 160: 6.6, 80: 6.4, 40: 5.8, 20: 6.2, 10: 4.8}, 'mars': {160: 712.3, 80: 497.9, 40: 392.3, 20: 274.8, 10: 140.2}}
### Deep divergence
- Pandia: {'cases': 21, 'orient_acc_lt1': 0, 'start_err_mean_range': [0.0, 54.5], 'cases_start_err_mean_le5': 15, 'start_err_max_overall': 132, 'wall_s_range': [0.87, 1.45], 'components_gt1': 10, 'per_depth': {'0.3': {'cases': 2, 'orient_acc_mean': 1.0, 'start_err_mean_mean': 0.0, 'start_err_mean_max': 0}, '0.4': {'cases': 3, 'orient_acc_mean': 1.0, 'start_err_mean_mean': 0.8, 'start_err_mean_max': 2.4}, '0.5': {'cases': 6, 'orient_acc_mean': 1.0, 'start_err_mean_mean': 1.55, 'start_err_mean_max': 9.3}, '0.6': {'cases': 6, 'orient_acc_mean': 1.0, 'start_err_mean_mean': 6.117, 'start_err_mean_max': 13.8}, '0.8': {'cases': 2, 'orient_acc_mean': 1.0, 'start_err_mean_mean': 15.75, 'start_err_mean_max': 29.8}, '1.0': {'cases': 2, 'orient_acc_mean': 1.0, 'start_err_mean_mean': 28.25, 'start_err_mean_max': 54.5}}}
- circuclust (id 0.5): {'cases': 21, 'orient_acc_lt1': 2, 'start_err_mean_range': [0.0, 2346.8], 'cases_start_err_mean_le5': 18, 'start_err_max_overall': 7704, 'wall_s_range': [1.24, 47.24], 'components_gt1': 0, 'per_depth': {'0.3': {'cases': 2, 'orient_acc_mean': 1.0, 'start_err_mean_mean': 0.0, 'start_err_mean_max': 0}, '0.4': {'cases': 3, 'orient_acc_mean': 1.0, 'start_err_mean_mean': 0.7, 'start_err_mean_max': 2.1}, '0.5': {'cases': 6, 'orient_acc_mean': 1.0, 'start_err_mean_mean': 2.717, 'start_err_mean_max': 14.2}, '0.6': {'cases': 6, 'orient_acc_mean': 1.0, 'start_err_mean_mean': 1.133, 'start_err_mean_max': 2.5}, '0.8': {'cases': 2, 'orient_acc_mean': 1.0, 'start_err_mean_mean': 1173.4, 'start_err_mean_max': 2346.8}, '1.0': {'cases': 2, 'orient_acc_mean': 0.75, 'start_err_mean_mean': 1107.639, 'start_err_mean_max': 2213.5}}}
- circuclust (id 0.3): {'cases': 21, 'orient_acc_lt1': 0, 'start_err_mean_range': [0.0, 71.6], 'cases_start_err_mean_le5': 18, 'start_err_max_overall': 619, 'wall_s_range': [1.13, 29.89], 'components_gt1': 0, 'per_depth': {'0.3': {'cases': 2, 'orient_acc_mean': 1.0, 'start_err_mean_mean': 0.0, 'start_err_mean_max': 0}, '0.4': {'cases': 3, 'orient_acc_mean': 1.0, 'start_err_mean_mean': 0.7, 'start_err_mean_max': 2.1}, '0.5': {'cases': 6, 'orient_acc_mean': 1.0, 'start_err_mean_mean': 2.717, 'start_err_mean_max': 14.2}, '0.6': {'cases': 6, 'orient_acc_mean': 1.0, 'start_err_mean_mean': 1.133, 'start_err_mean_max': 2.5}, '0.8': {'cases': 2, 'orient_acc_mean': 1.0, 'start_err_mean_mean': 35.8, 'start_err_mean_max': 71.6}, '1.0': {'cases': 2, 'orient_acc_mean': 1.0, 'start_err_mean_mean': 7.7, 'start_err_mean_max': 13.5}}}
- anvi'o: {'cases': 21, 'orient_acc_lt1': 21, 'start_err_mean_range': None, 'cases_start_err_mean_le5': 0, 'start_err_max_overall': 0, 'wall_s_range': None, 'components_gt1': 0, 'per_depth': {'0.3': {'cases': 2, 'orient_acc_mean': None, 'start_err_mean_mean': None, 'start_err_mean_max': 0}, '0.4': {'cases': 3, 'orient_acc_mean': None, 'start_err_mean_mean': None, 'start_err_mean_max': 0}, '0.5': {'cases': 6, 'orient_acc_mean': None, 'start_err_mean_mean': None, 'start_err_mean_max': 0}, '0.6': {'cases': 6, 'orient_acc_mean': None, 'start_err_mean_mean': None, 'start_err_mean_max': 0}, '0.8': {'cases': 2, 'orient_acc_mean': None, 'start_err_mean_mean': None, 'start_err_mean_max': 0}, '1.0': {'cases': 2, 'orient_acc_mean': None, 'start_err_mean_mean': None, 'start_err_mean_max': 0}}, 'failed': 21, 'failed_by_depth': {'0.3': 2, '0.4': 3, '0.5': 6, '0.6': 6, '0.8': 2, '1.0': 2}}
  - d0.3_s101: P orient 1.000, serr mean 0.0 max 0, wall 0.9, comps 1; C orient 1.000, serr mean 0.0 max 0, wall 2.2; C3 orient 1.000, serr mean 0.0 max 0, wall 2.2; A FAILED (rc 1, 1.0 s)
  - d0.3_s102: P orient 1.000, serr mean 0.0 max 0, wall 1.1, comps 1; C orient 1.000, serr mean 0.0 max 0, wall 3.1; C3 orient 1.000, serr mean 0.0 max 0, wall 3.0; A FAILED (rc 1, 1.0 s)
  - d0.4_s101: P orient 1.000, serr mean 0.0 max 0, wall 1.0, comps 1; C orient 1.000, serr mean 2.1 max 11, wall 1.3; C3 orient 1.000, serr mean 2.1 max 11, wall 1.1; A FAILED (rc 1, 1.0 s)
  - d0.4_s102: P orient 1.000, serr mean 2.4 max 12, wall 1.2, comps 1; C orient 1.000, serr mean 0.0 max 0, wall 6.2; C3 orient 1.000, serr mean 0.0 max 0, wall 6.1; A FAILED (rc 1, 1.0 s)
  - d0.4_s103: P orient 1.000, serr mean 0.0 max 0, wall 0.9, comps 1; C orient 1.000, serr mean 0.0 max 0, wall 1.2; C3 orient 1.000, serr mean 0.0 max 0, wall 1.2; A FAILED (rc 1, 1.0 s)
  - d0.5_s101: P orient 1.000, serr mean 0.0 max 0, wall 1.0, comps 1; C orient 1.000, serr mean 0.2 max 2, wall 1.7; C3 orient 1.000, serr mean 0.2 max 2, wall 1.6; A FAILED (rc 1, 1.0 s)
  - d0.5_s102: P orient 1.000, serr mean 9.3 max 31, wall 1.3, comps 1; C orient 1.000, serr mean 0.1 max 1, wall 2.0; C3 orient 1.000, serr mean 0.1 max 1, wall 2.1; A FAILED (rc 1, 1.0 s)
  - d0.5_s103: P orient 1.000, serr mean 0.0 max 0, wall 1.1, comps 1; C orient 1.000, serr mean 0.2 max 1, wall 3.3; C3 orient 1.000, serr mean 0.2 max 1, wall 3.3; A FAILED (rc 1, 1.0 s)
  - d0.5_s104: P orient 1.000, serr mean 0.0 max 0, wall 1.1, comps 1; C orient 1.000, serr mean 1.4 max 5, wall 1.5; C3 orient 1.000, serr mean 1.4 max 5, wall 1.6; A FAILED (rc 1, 1.0 s)
  - d0.5_s105: P orient 1.000, serr mean 0.0 max 0, wall 1.3, comps 1; C orient 1.000, serr mean 0.2 max 2, wall 2.0; C3 orient 1.000, serr mean 0.2 max 2, wall 2.2; A FAILED (rc 1, 1.0 s)
  - d0.5_s106: P orient 1.000, serr mean 0.0 max 0, wall 1.3, comps 1; C orient 1.000, serr mean 14.2 max 141, wall 1.4; C3 orient 1.000, serr mean 14.2 max 141, wall 1.4; A FAILED (rc 1, 1.0 s)
  - d0.6_s101: P orient 1.000, serr mean 1.2 max 12, wall 1.1, comps 2; C orient 1.000, serr mean 0.0 max 0, wall 2.8; C3 orient 1.000, serr mean 0.0 max 0, wall 2.9; A FAILED (rc 1, 1.0 s)
  - d0.6_s102: P orient 1.000, serr mean 3.2 max 8, wall 1.2, comps 3; C orient 1.000, serr mean 2.5 max 10, wall 2.9; C3 orient 1.000, serr mean 2.5 max 10, wall 2.8; A FAILED (rc 1, 1.0 s)
  - d0.6_s103: P orient 1.000, serr mean 8.6 max 42, wall 1.2, comps 2; C orient 1.000, serr mean 2.2 max 11, wall 3.0; C3 orient 1.000, serr mean 2.2 max 11, wall 3.0; A FAILED (rc 1, 1.0 s)
  - d0.6_s104: P orient 1.000, serr mean 13.8 max 37, wall 1.3, comps 2; C orient 1.000, serr mean 2.0 max 4, wall 2.9; C3 orient 1.000, serr mean 2.0 max 4, wall 2.8; A FAILED (rc 1, 1.0 s)
  - d0.6_s105: P orient 1.000, serr mean 5.3 max 53, wall 1.1, comps 2; C orient 1.000, serr mean 0.1 max 1, wall 5.9; C3 orient 1.000, serr mean 0.1 max 1, wall 5.6; A FAILED (rc 1, 1.0 s)
  - d0.6_s106: P orient 1.000, serr mean 4.6 max 34, wall 1.2, comps 4; C orient 1.000, serr mean 0.0 max 0, wall 6.5; C3 orient 1.000, serr mean 0.0 max 0, wall 6.6; A FAILED (rc 1, 1.0 s)
  - d0.8_s101: P orient 1.000, serr mean 1.7 max 17, wall 1.2, comps 2; C orient 1.000, serr mean 0.0 max 0, wall 18.8; C3 orient 1.000, serr mean 0.0 max 0, wall 18.9; A FAILED (rc 1, 1.0 s)
  - d0.8_s102: P orient 1.000, serr mean 29.8 max 108, wall 1.4, comps 5; C orient 1.000, serr mean 2346.8 max 4695, wall 17.9; C3 orient 1.000, serr mean 71.6 max 619, wall 25.8; A FAILED (rc 1, 1.0 s)
  - d1.0_s101: P orient 1.000, serr mean 2.0 max 20, wall 1.4, comps 2; C orient 0.900, serr mean 1.8 max 8, wall 4.3; C3 orient 1.000, serr mean 1.9 max 8, wall 4.2; A FAILED (rc 1, 1.0 s)
  - d1.0_s102: P orient 1.000, serr mean 54.5 max 132, wall 1.3, comps 5; C orient 0.600, serr mean 2213.5 max 7704, wall 47.2; C3 orient 1.000, serr mean 13.5 max 44, wall 29.9; A FAILED (rc 1, 1.0 s)
### Sarcopterygii as deposited
- wall 20.1 s, peak RSS 252 MB (/usr/bin/time -v), exit 0; user+sys 34.1 s
- placed 136/136, components 1, flipped ['MW551526.1', 'OL677847.1'], start-flagged [], partial alignments 6, inversion-flagged []; run.json {'n_sequences': 136, 'n_placed': 136, 'n_flipped': 2, 'n_components': 1, 'n_start_flags': 0, 'start_snap_bp': 32, 'elapsed_s': 20.05}
- minority-strand records ['MW551526.1', 'OL677847.1'], reverse-complemented by Pandia: ['MW551526.1', 'OL677847.1']
- MSA of output: entropy 0.1750, 32678 columns, orient 1.000; as deposited: entropy 0.1890, 42687 columns
### Held-out simulations
- cases 80; records {'pandia': 80, 'circuclust': 80, 'circuclust_id03': 80, 'anvio': 80, 'input': 0}
- pandia_vs_circuclust: a wins 1 {'entropy': 1}, b wins 1 {'entropy': 1}, ties 78
- pandia_vs_circuclust_id03: a wins 1 {'entropy': 1}, b wins 1 {'entropy': 1}, ties 78
- circuclust_vs_circuclust_id03: a wins 0 {}, b wins 0 {}, ties 80
- pandia_vs_anvio: a wins 46 {'entropy': 16, 'orientation': 3, 'failure': 27}, b wins 0 {}, ties 34
- circuclust_id03_vs_anvio: a wins 46 {'entropy': 16, 'orientation': 3, 'failure': 27}, b wins 0 {}, ties 34
- start Pandia: per-case mean max 1.50, cases at 0 77/80, frac within 10 1.0000
- start circuclust (id 0.5): per-case mean max 9.90, cases at 0 67/80, frac within 10 0.9954
- start circuclust (id 0.3): per-case mean max 9.90, cases at 0 67/80, frac within 10 0.9954
- start anvi'o: per-case mean max 155.20, cases at 0 10/53, frac within 10 0.8541
- pandia main vs held-out start: {'main': {'cases': 80, 'mean_of_case_means': 0.0375, 'max_case_mean': 3.0, 'cases_zero': 79, 'frac_within10': 1.0}, 'heldout': {'cases': 80, 'mean_of_case_means': 0.0293, 'max_case_mean': 1.5, 'cases_zero': 77, 'frac_within10': 1.0}}
- orientation Pandia: cases < 1: 0, misoriented 0
- orientation circuclust (id 0.5): cases < 1: 0, misoriented 0
- orientation circuclust (id 0.3): cases < 1: 0, misoriented 0
- orientation anvi'o: cases < 1: 3, misoriented 4
- SP vs circuclust (id 0.5): P higher 24, lower 25, equal 31
- SP vs circuclust (id 0.3): P higher 24, lower 25, equal 31
- SP vs anvi'o: P higher 40, lower 5, equal 8

## 10. anvi'o runs (anvi-reorient-genomes v9, defaults, reference chosen automatically)

Aborted: rc != 0 and no output (a failed run). Omitted genomes: genomes of a completed run with no single output record (anvio_status.tsv n_records != 1); evaluate.py counts them as invalid. Misoriented written genome: valid but not in the modal orientation. Statuses from anvi'o's final report.

- **main**: 142 runs, 103 completed, 39 aborted (wall of aborted runs [1.8, 2.3] s); not correctly oriented incl. aborted 39 (completed with orient_acc < 1: 0)
  - aborted by group: sim n=10 d=0.2 R 1/5; sim n=10 d=0.3 R 5/5; sim n=10 d=0.4 R 5/5; sim n=10 d=0.3 R+RC 5/5; sim n=10 d=0.4 R+RC 5/5; sim n=25 d=0.3 R 3/3; sim n=50 d=0.3 R 2/2; Animals10 R 5/5; Animals10 R+RC 5/5; Tetrapoda R 1/1; Sarcopterygii R 1/1; Sarcopterygii R+RC 1/1
  - abort messages (last line of anvio.log matching 'Error'): {'RuntimeError: PAF output is empty; minimap2 did not produce any alignments.': 39}
  - completed runs with omitted genomes: 0, genomes omitted 0 {}
  - status of the 1970 genomes in completed runs: {'Trustworthy': 1719, 'Somewhat OK': 233, 'Not trustworthy': 18}
  - completed runs with a misoriented written genome: 0 (0 genomes; status {})
  - by status (valid genomes): Trustworthy: 1719 genomes, misoriented 0, start error <= 10 in 769/882; Somewhat OK: 233 genomes, misoriented 0, start error <= 10 in 9/30; Not trustworthy: 18 genomes, misoriented 0, start error <= 10 in 0/3
- **heldout**: 80 runs, 53 completed, 27 aborted (wall of aborted runs [1.9, 2.2] s); not correctly oriented incl. aborted 30 (completed with orient_acc < 1: 3)
  - aborted by group: sim n=10 d=0.2 R 2/5; sim n=10 d=0.3 R 5/5; sim n=10 d=0.3 R+RC 5/5; sim n=10 d=0.4 R 5/5; sim n=10 d=0.4 R+RC 5/5; sim n=25 d=0.3 R 3/3; sim n=50 d=0.3 R 2/2
  - abort messages (last line of anvio.log matching 'Error'): {'RuntimeError: PAF output is empty; minimap2 did not produce any alignments.': 27}
  - completed runs with an Error line in anvio.log: {'Config Error: Reorientation finished with failures. Please review the log output for details.': 3}
  - completed runs with omitted genomes: 3, genomes omitted 4 {'Failed': 4}; sim_n10_d0.2_shift_r5: ['L001 Failed', 'L008 Failed']; sim_n10_d0.2_shift_r7: ['L006 Failed']; sim_n10_d0.2_shift_rc_r8: ['L008 Failed']
  - status of the 905 genomes in completed runs: {'Trustworthy': 861, 'Somewhat OK': 35, 'Not trustworthy': 5, 'Failed': 4}
  - completed runs with a misoriented written genome: 0 (0 genomes; status {})
  - by status (valid genomes): Trustworthy: 861 genomes, misoriented 0, start error <= 10 in 761/861; Somewhat OK: 35 genomes, misoriented 0, start error <= 10 in 10/35; Not trustworthy: 5 genomes, misoriented 0, start error <= 10 in 2/5
- **scaling**: 7 runs, 7 completed, 0 aborted (wall of aborted runs None s); not correctly oriented incl. aborted 0 (completed with orient_acc < 1: 0)
  - completed runs with omitted genomes: 0, genomes omitted 0 {}
  - status of the 1270 genomes in completed runs: {'Trustworthy': 1270}
  - completed runs with a misoriented written genome: 0 (0 genomes; status {})
  - by status (valid genomes): Trustworthy: 1270 genomes, misoriented 0, start error <= 10 in 895/1270
- **stress**: 21 runs, 0 completed, 21 aborted (wall of aborted runs [1.0, 1.0] s); not correctly oriented incl. aborted 21 (completed with orient_acc < 1: 0)
  - aborted by group: stress d=0.3 2/2; stress d=0.4 3/3; stress d=0.5 6/6; stress d=0.6 6/6; stress d=0.8 2/2; stress d=1.0 2/2
  - abort messages (last line of anvio.log matching 'Error'): {'RuntimeError: PAF output is empty; minimap2 did not produce any alignments.': 21}
  - completed runs with omitted genomes: 0, genomes omitted 0 {}
  - status of the 0 genomes in completed runs: {}
  - completed runs with a misoriented written genome: 0 (0 genomes; status {})
  - by status (valid genomes): 
