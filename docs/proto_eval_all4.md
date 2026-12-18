# Prototype evaluation: window-and / masked-sum / combined


## Shard TRANSCRIPTOMIC_HUMAN_12 (TRANSCRIPTOMIC_HUMAN) — 1001 samples, |M_org ge2|=0, ubiq(>40% dctrl)=0

| mode | rho(CDS) | rho(CDS) exr | rho(lex) exr | CDS>=50 mean | inter mean | ratio | AUC(CDS80) |
|---|---:|---:|---:|---:|---:|---:|---:|
| baseline_sum | -0.044 | -0.046 | -0.087 |     140.4 |     144.2 |   0.97x | 0.470 |
| baseline_diff | -0.014 | -0.013 | -0.008 |      -4.1 |      -2.0 |   2.08x | 0.490 |
| baseline_dctrl | -0.015 | -0.019 | -0.079 |     144.5 |     146.2 |   0.99x | 0.490 |
| wand_m4 | +0.054 | +0.057 | +0.120 |      18.2 |      17.5 |   1.04x | 0.535 |
| comb_m4 | +nan | +nan | +nan |       0.0 |       0.0 |     nan | 0.500 |
| combOUT_m4 | +0.054 | +0.057 | +0.120 |      18.2 |      17.5 |   1.04x | 0.535 |
| wand_m5 | +0.032 | +0.034 | +0.101 |       2.6 |       2.5 |   1.04x | 0.520 |
| comb_m5 | +nan | +nan | +nan |       0.0 |       0.0 |     nan | 0.500 |
| combOUT_m5 | +0.032 | +0.034 | +0.101 |       2.6 |       2.5 |   1.04x | 0.520 |
| wand_m6 | +0.006 | +0.006 | +0.045 |       0.2 |       0.3 |   0.96x | 0.504 |
| comb_m6 | +nan | +nan | +nan |       0.0 |       0.0 |     nan | 0.500 |
| combOUT_m6 | +0.006 | +0.006 | +0.045 |       0.2 |       0.3 |   0.96x | 0.504 |
| wand_m7 | +0.039 | +0.038 | +0.031 |       0.0 |       0.0 |   2.00x | 0.504 |
| comb_m7 | +nan | +nan | +nan |       0.0 |       0.0 |     nan | 0.500 |
| combOUT_m7 | +0.039 | +0.038 | +0.031 |       0.0 |       0.0 |   2.00x | 0.504 |
| wand_m8 | +0.022 | +0.022 | +0.023 |       0.0 |       0.0 |     inf | 0.500 |
| comb_m8 | +nan | +nan | +nan |       0.0 |       0.0 |     nan | 0.500 |
| combOUT_m8 | +0.022 | +0.022 | +0.023 |       0.0 |       0.0 |     inf | 0.500 |
| wand_f0.75 | -0.052 | -0.054 | -0.061 |       0.3 |       0.6 |   0.57x | 0.477 |
| wand_f0.875 | +0.019 | +0.017 | +0.005 |       0.0 |       0.0 |   1.04x | 0.502 |
| wand_f1.0 | -0.011 | -0.013 | -0.024 |       0.0 |       0.0 |   0.53x | 0.499 |
| msum_ge1 | -0.052 | -0.055 | -0.097 |      50.6 |      53.2 |   0.95x | 0.465 |
| msum_ge2 | +nan | +nan | +nan |       0.0 |       0.0 |   0.00x | 0.500 |
| msum_ge3 | +nan | +nan | +nan |       0.0 |       0.0 |   0.00x | 0.500 |
| msum_no_ubiq | -0.044 | -0.046 | -0.086 |     140.4 |     144.1 |   0.97x | 0.471 |
| msum_ge2_no_ubiq | +nan | +nan | +nan |       0.0 |       0.0 |     nan | 0.500 |

_dctrl null wandD_m4: mean 18.7 p99 96 max 383_

_dctrl null wandD_m5: mean 2.7 p99 17 max 96_

_dctrl null wandD_m6: mean 0.3 p99 3 max 16_

_dctrl null wandD_m7: mean 0.0 p99 1 max 2_

_dctrl null wandD_m8: mean 0.0 p99 0 max 1_

**best non-baseline mode:** `wand_m4` rho(CDS exr)=+0.057, ratio=1.04x, AUC=0.535

### PFA_0310c (positive_multiexon) [span 264946-269912, n=4942]
  overall: baseline mean 147.8 | msum_ge1 54.90 | msum_ge2 0.00
  exon     n=3687: baseline    148.0 | msum_ge1  54.85 | msum_ge2   0.00
  flank    n= 976: baseline    153.9 | msum_ge1  58.64 | msum_ge2   0.00
    265776:exon    msum_ge2   0.00 (n=50)
    265776:intron  msum_ge2   0.00 (n=50)
    265912:intron  msum_ge2   0.00 (n=50)
    265912:exon    msum_ge2   0.00 (n=50)
    266211:exon    msum_ge2   0.00 (n=50)
    266211:intron  msum_ge2   0.00 (n=50)
    266354:intron  msum_ge2   0.00 (n=50)
    266354:exon    msum_ge2   0.00 (n=50)
  linkage (>=50% exon coverage, all samples):
    exon1&exon2: 0
    exon1&exon3: 0
    exon2&exon3: 0
    exon1&intron1: 0
    exon1&intron2: 0
    exon1&intergenic_1: 0
    (|M_org ge2|=0, ge1=355)

### RESA (positive_multiexon) [span 98551-103015, n=4440]
  overall: baseline mean 144.9 | msum_ge1 53.47 | msum_ge2 0.00
  exon     n=3258: baseline    140.8 | msum_ge1  50.05 | msum_ge2   0.00
  flank    n= 976: baseline    162.7 | msum_ge1  67.61 | msum_ge2   0.00
    99246:exon     msum_ge2   0.00 (n=50)
    99246:intron   msum_ge2   0.00 (n=50)
    99452:intron   msum_ge2   0.00 (n=50)
    99452:exon     msum_ge2   0.00 (n=50)
  linkage (>=50% exon coverage, all samples):
    exon1&exon2: 0
    exon1&intron1: 0
    exon1&intergenic_1: 0
    (|M_org ge2|=0, ge1=355)

### PFA_0665w_5p (positive_multiexon) [span 531200-535600, n=4376]
  overall: baseline mean 137.3 | msum_ge1 48.64 | msum_ge2 0.00
  exon     n=4109: baseline    137.6 | msum_ge1  48.95 | msum_ge2   0.00
    531787:exon    msum_ge2   0.00 (n=50)
    531787:intron  msum_ge2   0.00 (n=50)
    531896:intron  msum_ge2   0.00 (n=50)
    531896:exon    msum_ge2   0.00 (n=50)
    533215:exon    msum_ge2   0.00 (n=50)
    533215:intron  msum_ge2   0.00 (n=50)
    533373:intron  msum_ge2   0.00 (n=50)
    533373:exon    msum_ge2   0.00 (n=50)
  linkage (>=50% exon coverage, all samples):
    exon1&exon2: 0
    exon1&exon3: 0
    exon2&exon3: 0
    exon1&intron1: 0
    exon1&intron2: 0
    exon1&intergenic_1: 0
    (|M_org ge2|=0, ge1=355)

### PFA_0615w (artifact_outlier) [span 487148-488835, n=1663]
  overall: baseline mean 152.0 | msum_ge1 57.80 | msum_ge2 0.00
  exon     n= 567: baseline    153.8 | msum_ge1  55.58 | msum_ge2   0.00
  flank    n= 976: baseline    151.1 | msum_ge1  59.01 | msum_ge2   0.00
    487735:exon    msum_ge2   0.00 (n=50)
    487735:intron  msum_ge2   0.00 (n=50)
    487855:intron  msum_ge2   0.00 (n=50)
    487855:exon    msum_ge2   0.00 (n=50)
  linkage (>=50% exon coverage, all samples):
    exon1&exon2: 0
    exon1&intron1: 9
    exon1&intergenic_1: 0
    (|M_org ge2|=0, ge1=355)

### PFA_0660w (artifact_outlier) [span 522028-524801, n=2749]
  overall: baseline mean 154.2 | msum_ge1 60.41 | msum_ge2 0.00
  exon     n=1209: baseline    156.1 | msum_ge1  62.54 | msum_ge2   0.00
  flank    n= 976: baseline    135.3 | msum_ge1  48.41 | msum_ge2   0.00
    522639:exon    msum_ge2   0.00 (n=50)
    522639:intron  msum_ge2   0.00 (n=50)
    522867:intron  msum_ge2   0.00 (n=50)
    522867:exon    msum_ge2   0.00 (n=50)
    522999:exon    msum_ge2   0.00 (n=50)
    522999:intron  msum_ge2   0.00 (n=50)
    523117:intron  msum_ge2   0.00 (n=50)
    523117:exon    msum_ge2   0.00 (n=50)
    523517:exon    msum_ge2   0.00 (n=50)
    523517:intron  msum_ge2   0.00 (n=50)
    523735:intron  msum_ge2   0.00 (n=50)
    523735:exon    msum_ge2   0.00 (n=50)
  linkage (>=50% exon coverage, all samples):
    exon1&exon2: 1
    exon1&exon3: 0
    exon1&exon4: 1
    exon2&exon3: 0
    exon2&exon4: 0
    exon3&exon4: 0
    exon1&intron1: 0
    exon1&intron2: 9
    exon1&intron3: 9
    exon1&intergenic_1: 0
    (|M_org ge2|=0, ge1=355)

### 28S_rRNA (conserved_rrna) [span 478427-480427, n=1976]
  overall: baseline mean 149.5 | msum_ge1 54.74 | msum_ge2 0.00

### intergenic_1 (intergenic) [span 514000-517000, n=2976]
  overall: baseline mean 136.2 | msum_ge1 47.67 | msum_ge2 0.00

### intergenic_2 (intergenic) [span 459000-462000, n=2976]
  overall: baseline mean 163.5 | msum_ge1 68.36 | msum_ge2 0.00

## Shard TRANSCRIPTOMIC_HUMAN_23_0 (TRANSCRIPTOMIC_HUMAN) — 131072 samples, |M_org ge2|=24673, ubiq(>40% dctrl)=0

| mode | rho(CDS) | rho(CDS) exr | rho(lex) exr | CDS>=50 mean | inter mean | ratio | AUC(CDS80) |
|---|---:|---:|---:|---:|---:|---:|---:|
| baseline_sum | -0.026 | -0.024 | -0.044 |   22343.6 |   22712.3 |   0.98x | 0.482 |
| baseline_diff | -0.018 | -0.013 | +0.011 |     -21.7 |     189.4 |  -0.11x | 0.487 |
| baseline_dctrl | -0.013 | -0.017 | -0.062 |   22365.4 |   22523.0 |   0.99x | 0.493 |
| wand_m4 | +0.056 | +0.061 | +0.127 |    5014.5 |    4628.7 |   1.08x | 0.537 |
| comb_m4 | +0.058 | +0.062 | +0.126 |    2069.3 |    1894.7 |   1.09x | 0.538 |
| combOUT_m4 | +0.055 | +0.060 | +0.128 |    2945.2 |    2734.0 |   1.08x | 0.536 |
| wand_m5 | +0.073 | +0.077 | +0.159 |     996.1 |     869.7 |   1.15x | 0.547 |
| comb_m5 | +0.075 | +0.079 | +0.161 |     477.7 |     415.9 |   1.15x | 0.549 |
| combOUT_m5 | +0.070 | +0.075 | +0.155 |     518.4 |     453.9 |   1.14x | 0.545 |
| wand_m6 | +0.100 | +0.105 | +0.218 |     152.0 |     113.7 |   1.34x | 0.565 |
| comb_m6 | +0.113 | +0.117 | +0.237 |      81.8 |      62.1 |   1.32x | 0.573 |
| combOUT_m6 | +0.078 | +0.083 | +0.183 |      70.3 |      51.6 |   1.36x | 0.551 |
| wand_m7 | +0.198 | +0.203 | +0.402 |      20.1 |       9.8 |   2.04x | 0.626 |
| comb_m7 | +0.225 | +0.230 | +0.440 |      12.4 |       6.1 |   2.01x | 0.642 |
| combOUT_m7 | +0.054 | +0.060 | +0.155 |       7.7 |       3.7 |   2.09x | 0.534 |
| wand_m8 | +0.318 | +0.322 | +0.550 |       3.0 |       0.8 |   3.87x | 0.672 |
| comb_m8 | +0.337 | +0.341 | +0.568 |       2.5 |       0.6 |   3.98x | 0.680 |
| combOUT_m8 | -0.011 | -0.004 | +0.070 |       0.5 |       0.2 |   3.43x | 0.497 |
| wand_f0.75 | +0.023 | +0.027 | +0.055 |     189.9 |     229.7 |   0.83x | 0.514 |
| wand_f0.875 | +0.144 | +0.149 | +0.299 |      22.3 |      20.9 |   1.06x | 0.591 |
| wand_f1.0 | +0.189 | +0.191 | +0.299 |       5.7 |      12.6 |   0.45x | 0.612 |
| msum_ge1 | -0.032 | -0.031 | -0.061 |   13036.2 |   13302.7 |   0.98x | 0.477 |
| msum_ge2 | -0.020 | -0.019 | -0.038 |    5723.4 |    5792.6 |   0.99x | 0.486 |
| msum_ge3 | -0.006 | -0.004 | -0.007 |     805.5 |     810.1 |   0.99x | 0.495 |
| msum_no_ubiq | -0.025 | -0.023 | -0.044 |   22343.6 |   22697.7 |   0.98x | 0.482 |
| msum_ge2_no_ubiq | -0.020 | -0.019 | -0.038 |    5723.4 |    5792.6 |   0.99x | 0.486 |

_dctrl null wandD_m4: mean 4589.4 p99 24647 max 48703_

_dctrl null wandD_m5: mean 834.9 p99 7175 max 19510_

_dctrl null wandD_m6: mean 102.9 p99 1197 max 6006_

_dctrl null wandD_m7: mean 7.8 p99 109 max 1131_

_dctrl null wandD_m8: mean 0.3 p99 4 max 76_

**best non-baseline mode:** `comb_m8` rho(CDS exr)=+0.341, ratio=3.98x, AUC=0.680

### PFA_0310c (positive_multiexon) [span 264946-269912, n=4942]
  overall: baseline mean 24443.1 | msum_ge1 14382.87 | msum_ge2 6222.37
  exon     n=3687: baseline  24044.5 | msum_ge1 14102.53 | msum_ge2 6099.35
  flank    n= 976: baseline  26965.5 | msum_ge1 16153.12 | msum_ge2 6952.70
    265776:exon    msum_ge2 6380.56 (n=50)
    265776:intron  msum_ge2 5481.24 (n=50)
    265912:intron  msum_ge2 5649.76 (n=50)
    265912:exon    msum_ge2 4723.40 (n=50)
    266211:exon    msum_ge2 5710.94 (n=50)
    266211:intron  msum_ge2 5895.94 (n=50)
    266354:intron  msum_ge2 4786.22 (n=50)
    266354:exon    msum_ge2 5289.42 (n=50)
  linkage (>=50% exon coverage, all samples):
    exon1&exon2: 22
    exon1&exon3: 4
    exon2&exon3: 5
    exon1&intron1: 31
    exon1&intron2: 19
    exon1&intergenic_1: 2
    (|M_org ge2|=24673, ge1=67913)

### RESA (positive_multiexon) [span 98551-103015, n=4440]
  overall: baseline mean 22945.8 | msum_ge1 13337.58 | msum_ge2 5780.55
  exon     n=3258: baseline  22209.2 | msum_ge1 12816.05 | msum_ge2 5636.43
  flank    n= 976: baseline  26009.7 | msum_ge1 15495.29 | msum_ge2 6400.47
    99246:exon     msum_ge2 5995.18 (n=50)
    99246:intron   msum_ge2 5659.76 (n=50)
    99452:intron   msum_ge2 5111.46 (n=50)
    99452:exon     msum_ge2 5518.00 (n=50)
  linkage (>=50% exon coverage, all samples):
    exon1&exon2: 2
    exon1&intron1: 53
    exon1&intergenic_1: 0
    (|M_org ge2|=24673, ge1=67913)

### PFA_0665w_5p (positive_multiexon) [span 531200-535600, n=4376]
  overall: baseline mean 21759.9 | msum_ge1 12678.40 | msum_ge2 5600.83
  exon     n=4109: baseline  21803.7 | msum_ge1 12710.21 | msum_ge2 5607.70
    531787:exon    msum_ge2 5025.16 (n=50)
    531787:intron  msum_ge2 5692.56 (n=50)
    531896:intron  msum_ge2 4954.70 (n=50)
    531896:exon    msum_ge2 5009.92 (n=50)
    533215:exon    msum_ge2 6207.40 (n=50)
    533215:intron  msum_ge2 5153.10 (n=50)
    533373:intron  msum_ge2 5975.88 (n=50)
    533373:exon    msum_ge2 5991.78 (n=50)
  linkage (>=50% exon coverage, all samples):
    exon1&exon2: 2
    exon1&exon3: 2
    exon2&exon3: 4
    exon1&intron1: 421
    exon1&intron2: 193
    exon1&intergenic_1: 2
    (|M_org ge2|=24673, ge1=67913)

### PFA_0615w (artifact_outlier) [span 487148-488835, n=1663]
  overall: baseline mean 23989.7 | msum_ge1 14307.38 | msum_ge2 6111.07
  exon     n= 567: baseline  25745.2 | msum_ge1 15173.01 | msum_ge2 6549.24
  flank    n= 976: baseline  23481.5 | msum_ge1 14120.76 | msum_ge2 5988.18
    487735:exon    msum_ge2 5764.46 (n=50)
    487735:intron  msum_ge2 4756.14 (n=50)
    487855:intron  msum_ge2 4721.46 (n=50)
    487855:exon    msum_ge2 5785.00 (n=50)
  linkage (>=50% exon coverage, all samples):
    exon1&exon2: 88
    exon1&intron1: 246
    exon1&intergenic_1: 2
    (|M_org ge2|=24673, ge1=67913)

### PFA_0660w (artifact_outlier) [span 522028-524801, n=2749]
  overall: baseline mean 26291.3 | msum_ge1 15713.73 | msum_ge2 6690.62
  exon     n=1209: baseline  27920.0 | msum_ge1 16853.54 | msum_ge2 7107.95
  flank    n= 976: baseline  22703.2 | msum_ge1 13231.13 | msum_ge2 5882.95
    522639:exon    msum_ge2 11890.40 (n=50)
    522639:intron  msum_ge2 5638.32 (n=50)
    522867:intron  msum_ge2 5532.82 (n=50)
    522867:exon    msum_ge2 9084.96 (n=50)
    522999:exon    msum_ge2 5255.34 (n=50)
    522999:intron  msum_ge2 4272.04 (n=50)
    523117:intron  msum_ge2 12136.52 (n=50)
    523117:exon    msum_ge2 8629.52 (n=50)
    523517:exon    msum_ge2 5291.10 (n=50)
    523517:intron  msum_ge2 7773.20 (n=50)
    523735:intron  msum_ge2 6070.34 (n=50)
    523735:exon    msum_ge2 10467.28 (n=50)
  linkage (>=50% exon coverage, all samples):
    exon1&exon2: 922
    exon1&exon3: 2444
    exon1&exon4: 1007
    exon2&exon3: 284
    exon2&exon4: 105
    exon3&exon4: 370
    exon1&intron1: 1675
    exon1&intron2: 10901
    exon1&intron3: 2332
    exon1&intergenic_1: 3
    (|M_org ge2|=24673, ge1=67913)

### 28S_rRNA (conserved_rrna) [span 478427-480427, n=1976]
  overall: baseline mean 27883.1 | msum_ge1 15624.62 | msum_ge2 6679.31

### intergenic_1 (intergenic) [span 514000-517000, n=2976]
  overall: baseline mean 21877.8 | msum_ge1 12619.12 | msum_ge2 5584.90

### intergenic_2 (intergenic) [span 459000-462000, n=2976]
  overall: baseline mean 24851.5 | msum_ge1 14954.02 | msum_ge2 6240.03

## Shard TRANSCRIPTOMIC_HUMAN_25_0 (TRANSCRIPTOMIC_HUMAN) — 131072 samples, |M_org ge2|=63200, ubiq(>40% dctrl)=0

| mode | rho(CDS) | rho(CDS) exr | rho(lex) exr | CDS>=50 mean | inter mean | ratio | AUC(CDS80) |
|---|---:|---:|---:|---:|---:|---:|---:|
| baseline_sum | -0.008 | -0.005 | -0.003 |   23543.7 |   23800.4 |   0.99x | 0.494 |
| baseline_diff | +0.004 | +0.005 | -0.002 |    -408.9 |    -409.2 |   1.00x | 0.503 |
| baseline_dctrl | -0.018 | -0.018 | -0.009 |   23952.6 |   24209.6 |   0.99x | 0.486 |
| wand_m4 | +0.047 | +0.051 | +0.126 |    5117.8 |    5334.6 |   0.96x | 0.530 |
| comb_m4 | +0.047 | +0.051 | +0.125 |    3797.2 |    3891.3 |   0.98x | 0.530 |
| combOUT_m4 | +0.049 | +0.054 | +0.128 |    1320.7 |    1443.3 |   0.92x | 0.531 |
| wand_m5 | +0.064 | +0.069 | +0.164 |     882.2 |    1096.5 |   0.80x | 0.541 |
| comb_m5 | +0.064 | +0.069 | +0.164 |     711.0 |     845.5 |   0.84x | 0.541 |
| combOUT_m5 | +0.061 | +0.067 | +0.158 |     171.2 |     251.0 |   0.68x | 0.540 |
| wand_m6 | +0.114 | +0.121 | +0.274 |     106.2 |     180.7 |   0.59x | 0.574 |
| comb_m6 | +0.116 | +0.123 | +0.279 |      92.0 |     144.9 |   0.64x | 0.575 |
| combOUT_m6 | +0.075 | +0.082 | +0.179 |      14.2 |      35.8 |   0.40x | 0.548 |
| wand_m7 | +0.223 | +0.230 | +0.495 |      13.4 |      23.0 |   0.58x | 0.643 |
| comb_m7 | +0.225 | +0.231 | +0.500 |      12.5 |      19.2 |   0.65x | 0.644 |
| combOUT_m7 | +0.040 | +0.048 | +0.096 |       0.9 |       3.9 |   0.23x | 0.518 |
| wand_m8 | +0.308 | +0.312 | +0.603 |       5.6 |       3.6 |   1.58x | 0.687 |
| comb_m8 | +0.309 | +0.313 | +0.604 |       5.4 |       3.3 |   1.65x | 0.687 |
| combOUT_m8 | +0.030 | +0.044 | +0.081 |       0.2 |       0.3 |   0.77x | 0.504 |
| wand_f0.75 | +0.041 | +0.046 | +0.124 |     170.5 |     272.7 |   0.63x | 0.526 |
| wand_f0.875 | +0.194 | +0.199 | +0.426 |      17.1 |      26.8 |   0.64x | 0.624 |
| wand_f1.0 | +0.251 | +0.251 | +0.477 |      10.2 |       8.3 |   1.23x | 0.657 |
| msum_ge1 | -0.009 | -0.006 | -0.006 |   17328.9 |   17517.1 |   0.99x | 0.494 |
| msum_ge2 | -0.006 | -0.004 | -0.001 |   13459.2 |   13573.5 |   0.99x | 0.495 |
| msum_ge3 | +0.002 | +0.004 | +0.012 |     717.8 |     718.5 |   1.00x | 0.500 |
| msum_no_ubiq | -0.007 | -0.005 | -0.002 |   23543.7 |   23785.0 |   0.99x | 0.495 |
| msum_ge2_no_ubiq | -0.006 | -0.004 | -0.001 |   13459.2 |   13573.5 |   0.99x | 0.495 |

_dctrl null wandD_m4: mean 5453.6 p99 47400 max 100365_

_dctrl null wandD_m5: mean 984.1 p99 13208 max 75461_

_dctrl null wandD_m6: mean 129.7 p99 1733 max 55307_

_dctrl null wandD_m7: mean 11.9 p99 117 max 15249_

_dctrl null wandD_m8: mean 0.4 p99 4 max 632_

**best non-baseline mode:** `comb_m8` rho(CDS exr)=+0.313, ratio=1.65x, AUC=0.687

### PFA_0310c (positive_multiexon) [span 264946-269912, n=4942]
  overall: baseline mean 26684.9 | msum_ge1 19602.93 | msum_ge2 15139.73
  exon     n=3687: baseline  25072.0 | msum_ge1 18397.34 | msum_ge2 14215.45
  flank    n= 976: baseline  33210.9 | msum_ge1 24474.62 | msum_ge2 18843.72
    265776:exon    msum_ge2 12209.92 (n=50)
    265776:intron  msum_ge2 14375.28 (n=50)
    265912:intron  msum_ge2 15522.20 (n=50)
    265912:exon    msum_ge2 12465.22 (n=50)
    266211:exon    msum_ge2 15301.66 (n=50)
    266211:intron  msum_ge2 15312.16 (n=50)
    266354:intron  msum_ge2 12333.44 (n=50)
    266354:exon    msum_ge2 15839.12 (n=50)
  linkage (>=50% exon coverage, all samples):
    exon1&exon2: 25
    exon1&exon3: 18
    exon2&exon3: 19
    exon1&intron1: 27
    exon1&intron2: 22
    exon1&intergenic_1: 9
    (|M_org ge2|=63200, ge1=86868)

### RESA (positive_multiexon) [span 98551-103015, n=4440]
  overall: baseline mean 25297.6 | msum_ge1 18546.10 | msum_ge2 14346.48
  exon     n=3258: baseline  24291.6 | msum_ge1 17786.70 | msum_ge2 13791.01
  flank    n= 976: baseline  29469.0 | msum_ge1 21673.96 | msum_ge2 16634.25
    99246:exon     msum_ge2 9233.48 (n=50)
    99246:intron   msum_ge2 10308.18 (n=50)
    99452:intron   msum_ge2 14660.70 (n=50)
    99452:exon     msum_ge2 11490.58 (n=50)
  linkage (>=50% exon coverage, all samples):
    exon1&exon2: 8
    exon1&intron1: 135
    exon1&intergenic_1: 7
    (|M_org ge2|=63200, ge1=86868)

### PFA_0665w_5p (positive_multiexon) [span 531200-535600, n=4376]
  overall: baseline mean 23864.4 | msum_ge1 17585.91 | msum_ge2 13680.87
  exon     n=4109: baseline  24022.8 | msum_ge1 17704.78 | msum_ge2 13769.33
    531787:exon    msum_ge2 12442.90 (n=50)
    531787:intron  msum_ge2 11611.44 (n=50)
    531896:intron  msum_ge2 13339.60 (n=50)
    531896:exon    msum_ge2 15344.20 (n=50)
    533215:exon    msum_ge2 15526.32 (n=50)
    533215:intron  msum_ge2 13902.68 (n=50)
    533373:intron  msum_ge2 13408.62 (n=50)
    533373:exon    msum_ge2 11551.24 (n=50)
  linkage (>=50% exon coverage, all samples):
    exon1&exon2: 6
    exon1&exon3: 6
    exon2&exon3: 6
    exon1&intron1: 8
    exon1&intron2: 4
    exon1&intergenic_1: 6
    (|M_org ge2|=63200, ge1=86868)

### PFA_0615w (artifact_outlier) [span 487148-488835, n=1663]
  overall: baseline mean 28228.7 | msum_ge1 20845.78 | msum_ge2 16094.49
  exon     n= 567: baseline  32576.6 | msum_ge1 23940.89 | msum_ge2 18499.23
  flank    n= 976: baseline  25817.8 | msum_ge1 19126.28 | msum_ge2 14746.04
    487735:exon    msum_ge2 13493.22 (n=50)
    487735:intron  msum_ge2 16119.42 (n=50)
    487855:intron  msum_ge2 13632.24 (n=50)
    487855:exon    msum_ge2 12144.68 (n=50)
  linkage (>=50% exon coverage, all samples):
    exon1&exon2: 96
    exon1&intron1: 13434
    exon1&intergenic_1: 9
    (|M_org ge2|=63200, ge1=86868)

### PFA_0660w (artifact_outlier) [span 522028-524801, n=2749]
  overall: baseline mean 30736.1 | msum_ge1 22584.57 | msum_ge2 17363.93
  exon     n=1209: baseline  32120.5 | msum_ge1 23591.41 | msum_ge2 18068.75
  flank    n= 976: baseline  24979.6 | msum_ge1 18354.09 | msum_ge2 14235.96
    522639:exon    msum_ge2 39686.90 (n=50)
    522639:intron  msum_ge2 16749.42 (n=50)
    522867:intron  msum_ge2 14972.02 (n=50)
    522867:exon    msum_ge2 30970.14 (n=50)
    522999:exon    msum_ge2 10062.30 (n=50)
    522999:intron  msum_ge2 16284.50 (n=50)
    523117:intron  msum_ge2 36234.68 (n=50)
    523117:exon    msum_ge2 19513.74 (n=50)
    523517:exon    msum_ge2 13825.22 (n=50)
    523517:intron  msum_ge2 28628.04 (n=50)
    523735:intron  msum_ge2 13046.16 (n=50)
    523735:exon    msum_ge2 28258.42 (n=50)
  linkage (>=50% exon coverage, all samples):
    exon1&exon2: 209
    exon1&exon3: 3921
    exon1&exon4: 68
    exon2&exon3: 125
    exon2&exon4: 12
    exon3&exon4: 63
    exon1&intron1: 1236
    exon1&intron2: 4231
    exon1&intron3: 3851
    exon1&intergenic_1: 9
    (|M_org ge2|=63200, ge1=86868)

### 28S_rRNA (conserved_rrna) [span 478427-480427, n=1976]
  overall: baseline mean 31477.0 | msum_ge1 22586.69 | msum_ge2 17304.05

### intergenic_1 (intergenic) [span 514000-517000, n=2976]
  overall: baseline mean 24228.1 | msum_ge1 17780.46 | msum_ge2 13824.55

### intergenic_2 (intergenic) [span 459000-462000, n=2976]
  overall: baseline mean 26321.8 | msum_ge1 19473.31 | msum_ge2 14993.64

## Shard TRANSCRIPTOMIC_HUMAN_28_2 (TRANSCRIPTOMIC_HUMAN) — 32768 samples, |M_org ge2|=30276, ubiq(>40% dctrl)=0

| mode | rho(CDS) | rho(CDS) exr | rho(lex) exr | CDS>=50 mean | inter mean | ratio | AUC(CDS80) |
|---|---:|---:|---:|---:|---:|---:|---:|
| baseline_sum | -0.051 | -0.051 | -0.071 |    5793.7 |    6046.8 |   0.96x | 0.470 |
| baseline_diff | -0.022 | -0.019 | -0.024 |     329.6 |     433.1 |   0.76x | 0.485 |
| baseline_dctrl | -0.026 | -0.029 | -0.038 |    5464.1 |    5613.7 |   0.97x | 0.487 |
| wand_m4 | +0.019 | +0.021 | +0.094 |    1265.8 |    1312.0 |   0.96x | 0.514 |
| comb_m4 | +0.019 | +0.021 | +0.094 |    1245.4 |    1288.8 |   0.97x | 0.514 |
| combOUT_m4 | +0.001 | +0.006 | +0.074 |      20.4 |      23.3 |   0.88x | 0.504 |
| wand_m5 | +0.098 | +0.103 | +0.264 |     254.7 |     280.5 |   0.91x | 0.564 |
| comb_m5 | +0.099 | +0.103 | +0.265 |     252.5 |     277.2 |   0.91x | 0.564 |
| combOUT_m5 | +0.002 | +0.009 | +0.072 |       2.2 |       3.2 |   0.68x | 0.503 |
| wand_m6 | +0.201 | +0.208 | +0.460 |      58.3 |      55.6 |   1.05x | 0.628 |
| comb_m6 | +0.202 | +0.209 | +0.461 |      58.1 |      55.2 |   1.05x | 0.628 |
| combOUT_m6 | -0.003 | +0.004 | +0.025 |       0.2 |       0.4 |   0.41x | 0.500 |
| wand_m7 | +0.264 | +0.271 | +0.569 |      29.6 |      13.8 |   2.14x | 0.662 |
| comb_m7 | +0.264 | +0.271 | +0.569 |      29.6 |      13.8 |   2.14x | 0.662 |
| combOUT_m7 | -0.004 | +0.002 | +0.012 |       0.0 |       0.0 |   0.21x | 0.499 |
| wand_m8 | +0.298 | +0.303 | +0.599 |      20.5 |       6.3 |   3.27x | 0.665 |
| comb_m8 | +0.298 | +0.303 | +0.599 |      20.5 |       6.3 |   3.27x | 0.665 |
| combOUT_m8 | -0.017 | +nan | +nan |       0.0 |       0.0 |   0.00x | 0.500 |
| wand_f0.75 | +0.156 | +0.162 | +0.372 |      70.5 |      79.5 |   0.89x | 0.599 |
| wand_f0.875 | +0.255 | +0.261 | +0.536 |      30.8 |      15.3 |   2.01x | 0.658 |
| wand_f1.0 | +0.254 | +0.257 | +0.508 |      23.8 |       9.6 |   2.48x | 0.652 |
| msum_ge1 | -0.050 | -0.050 | -0.071 |    5669.0 |    5913.2 |   0.96x | 0.470 |
| msum_ge2 | -0.049 | -0.050 | -0.071 |    5511.8 |    5747.4 |   0.96x | 0.470 |
| msum_ge3 | +0.007 | +0.007 | +0.021 |     393.9 |     392.0 |   1.00x | 0.505 |
| msum_no_ubiq | -0.050 | -0.051 | -0.070 |    5793.7 |    6042.9 |   0.96x | 0.470 |
| msum_ge2_no_ubiq | -0.049 | -0.050 | -0.071 |    5511.8 |    5747.4 |   0.96x | 0.470 |

_dctrl null wandD_m4: mean 1027.6 p99 8695 max 21990_

_dctrl null wandD_m5: mean 177.0 p99 2325 max 10921_

_dctrl null wandD_m6: mean 20.3 p99 340 max 2863_

_dctrl null wandD_m7: mean 1.4 p99 28 max 420_

_dctrl null wandD_m8: mean 0.0 p99 1 max 30_

**best non-baseline mode:** `wand_m8` rho(CDS exr)=+0.303, ratio=3.27x, AUC=0.665

### PFA_0310c (positive_multiexon) [span 264946-269912, n=4942]
  overall: baseline mean 6935.7 | msum_ge1 6785.54 | msum_ge2 6591.38
  exon     n=3687: baseline   6532.2 | msum_ge1 6390.92 | msum_ge2 6211.05
  flank    n= 976: baseline   8721.3 | msum_ge1 8530.94 | msum_ge2 8273.49
    265776:exon    msum_ge2 5739.76 (n=50)
    265776:intron  msum_ge2 5898.04 (n=50)
    265912:intron  msum_ge2 5720.50 (n=50)
    265912:exon    msum_ge2 6214.24 (n=50)
    266211:exon    msum_ge2 5849.26 (n=50)
    266211:intron  msum_ge2 6082.06 (n=50)
    266354:intron  msum_ge2 5693.14 (n=50)
    266354:exon    msum_ge2 4444.22 (n=50)
  linkage (>=50% exon coverage, all samples):
    exon1&exon2: 120
    exon1&exon3: 112
    exon2&exon3: 110
    exon1&intron1: 117
    exon1&intron2: 140
    exon1&intergenic_1: 66
    (|M_org ge2|=30276, ge1=31554)

### RESA (positive_multiexon) [span 98551-103015, n=4440]
  overall: baseline mean 6371.6 | msum_ge1 6232.36 | msum_ge2 6056.24
  exon     n=3258: baseline   5886.1 | msum_ge1 5756.34 | msum_ge2 5595.63
  flank    n= 976: baseline   8072.1 | msum_ge1 7898.91 | msum_ge2 7668.12
    99246:exon     msum_ge2 5667.06 (n=50)
    99246:intron   msum_ge2 7127.74 (n=50)
    99452:intron   msum_ge2 3489.82 (n=50)
    99452:exon     msum_ge2 3313.54 (n=50)
  linkage (>=50% exon coverage, all samples):
    exon1&exon2: 80
    exon1&intron1: 88
    exon1&intergenic_1: 58
    (|M_org ge2|=30276, ge1=31554)

### PFA_0665w_5p (positive_multiexon) [span 531200-535600, n=4376]
  overall: baseline mean 5761.1 | msum_ge1 5634.67 | msum_ge2 5475.63
  exon     n=4109: baseline   5790.2 | msum_ge1 5663.32 | msum_ge2 5503.26
    531787:exon    msum_ge2 5656.42 (n=50)
    531787:intron  msum_ge2 5273.52 (n=50)
    531896:intron  msum_ge2 4500.08 (n=50)
    531896:exon    msum_ge2 5348.76 (n=50)
    533215:exon    msum_ge2 4478.82 (n=50)
    533215:intron  msum_ge2 4723.62 (n=50)
    533373:intron  msum_ge2 4736.44 (n=50)
    533373:exon    msum_ge2 4090.60 (n=50)
  linkage (>=50% exon coverage, all samples):
    exon1&exon2: 6
    exon1&exon3: 9
    exon2&exon3: 18
    exon1&intron1: 9
    exon1&intron2: 7
    exon1&intergenic_1: 8
    (|M_org ge2|=30276, ge1=31554)

### PFA_0615w (artifact_outlier) [span 487148-488835, n=1663]
  overall: baseline mean 7656.6 | msum_ge1 7490.89 | msum_ge2 7269.32
  exon     n= 567: baseline   9331.5 | msum_ge1 9111.19 | msum_ge2 8818.52
  flank    n= 976: baseline   7041.2 | msum_ge1 6900.68 | msum_ge2 6708.98
    487735:exon    msum_ge2 5365.64 (n=50)
    487735:intron  msum_ge2 4098.56 (n=50)
    487855:intron  msum_ge2 3997.34 (n=50)
    487855:exon    msum_ge2 6213.42 (n=50)
  linkage (>=50% exon coverage, all samples):
    exon1&exon2: 151
    exon1&intron1: 238
    exon1&intergenic_1: 67
    (|M_org ge2|=30276, ge1=31554)

### PFA_0660w (artifact_outlier) [span 522028-524801, n=2749]
  overall: baseline mean 8356.6 | msum_ge1 8176.29 | msum_ge2 7932.45
  exon     n=1209: baseline   8824.5 | msum_ge1 8628.71 | msum_ge2 8362.84
  flank    n= 976: baseline   6512.4 | msum_ge1 6373.26 | msum_ge2 6193.88
    522639:exon    msum_ge2 20276.26 (n=50)
    522639:intron  msum_ge2 6609.66 (n=50)
    522867:intron  msum_ge2 5595.48 (n=50)
    522867:exon    msum_ge2 15807.50 (n=50)
    522999:exon    msum_ge2 5531.02 (n=50)
    522999:intron  msum_ge2 4923.70 (n=50)
    523117:intron  msum_ge2 23500.74 (n=50)
    523117:exon    msum_ge2 8606.86 (n=50)
    523517:exon    msum_ge2 4946.36 (n=50)
    523517:intron  msum_ge2 13571.46 (n=50)
    523735:intron  msum_ge2 4656.24 (n=50)
    523735:exon    msum_ge2 14641.98 (n=50)
  linkage (>=50% exon coverage, all samples):
    exon1&exon2: 4334
    exon1&exon3: 206
    exon1&exon4: 39
    exon2&exon3: 66
    exon2&exon4: 27
    exon3&exon4: 6
    exon1&intron1: 92
    exon1&intron2: 8120
    exon1&intron3: 12728
    exon1&intergenic_1: 68
    (|M_org ge2|=30276, ge1=31554)

### 28S_rRNA (conserved_rrna) [span 478427-480427, n=1976]
  overall: baseline mean 8569.8 | msum_ge1 8327.88 | msum_ge2 8053.51

### intergenic_1 (intergenic) [span 514000-517000, n=2976]
  overall: baseline mean 5516.3 | msum_ge1 5392.47 | msum_ge2 5241.26

### intergenic_2 (intergenic) [span 459000-462000, n=2976]
  overall: baseline mean 6197.8 | msum_ge1 6071.51 | msum_ge2 5904.43

## Go/No-Go (plan §5)

- **GO candidate** TRANSCRIPTOMIC_HUMAN_23_0/TRANSCRIPTOMIC_HUMAN `wand_m8`: rho=+0.322 ratio=3.87x AUC=0.672
- **GO candidate** TRANSCRIPTOMIC_HUMAN_23_0/TRANSCRIPTOMIC_HUMAN `comb_m8`: rho=+0.341 ratio=3.98x AUC=0.680
- **GO candidate** TRANSCRIPTOMIC_HUMAN_25_0/TRANSCRIPTOMIC_HUMAN `wand_m8`: rho=+0.312 ratio=1.58x AUC=0.687
- **GO candidate** TRANSCRIPTOMIC_HUMAN_25_0/TRANSCRIPTOMIC_HUMAN `comb_m8`: rho=+0.313 ratio=1.65x AUC=0.687
- **GO candidate** TRANSCRIPTOMIC_HUMAN_28_2/TRANSCRIPTOMIC_HUMAN `wand_m7`: rho=+0.271 ratio=2.14x AUC=0.662
- **GO candidate** TRANSCRIPTOMIC_HUMAN_28_2/TRANSCRIPTOMIC_HUMAN `comb_m7`: rho=+0.271 ratio=2.14x AUC=0.662
- **GO candidate** TRANSCRIPTOMIC_HUMAN_28_2/TRANSCRIPTOMIC_HUMAN `wand_m8`: rho=+0.303 ratio=3.27x AUC=0.665
- **GO candidate** TRANSCRIPTOMIC_HUMAN_28_2/TRANSCRIPTOMIC_HUMAN `comb_m8`: rho=+0.303 ratio=3.27x AUC=0.665
- **GO candidate** TRANSCRIPTOMIC_HUMAN_28_2/TRANSCRIPTOMIC_HUMAN `wand_f0.875`: rho=+0.261 ratio=2.01x AUC=0.658
- **GO candidate** TRANSCRIPTOMIC_HUMAN_28_2/TRANSCRIPTOMIC_HUMAN `wand_f1.0`: rho=+0.257 ratio=2.48x AUC=0.652

**Verdict: GO — implement in kmindex C++**
