# Hen arm model tables

Birds 25, EM alt AF 0.815, mean codon cov 1.80, hard calls {'ambiguous': 23, 'hom_alt': 1, 'noncarrier': 1}

## scar ~ dosage_post (quasipoisson, n=25, dispersion=6.4436)

| term | RR/OR | 95% CI | p |
|---|---|---|---|
| dosage_post | 1.1191 | [0.6943, 1.804] | 0.6441 |

Permutation p (perm_p_dosage_post): 0.6470705858828234

## scar ~ dosage_post (NB) (nb, n=25, dispersion=0.1529)

| term | RR/OR | 95% CI | p |
|---|---|---|---|
| dosage_post | 1.0899 | [0.7212, 1.647] | 0.6829 |

## scar ~ p_het + p_homalt (quasipoisson, n=25, dispersion=6.5428)

| term | RR/OR | 95% CI | p |
|---|---|---|---|
| p_het | 0.5414 | [0.0786, 3.7267] | 0.533 |
| p_homalt | 0.8016 | [0.1895, 3.3906] | 0.7637 |

Permutation p (perm_p_p_homalt): 0.767246550689862

## scar ~ p_het + p_homalt + log_mrpl30_cpm (quasipoisson, n=25, dispersion=5.5052)

| term | RR/OR | 95% CI | p |
|---|---|---|---|
| p_het | 0.4103 | [0.0671, 2.5101] | 0.335 |
| p_homalt | 0.5937 | [0.1512, 2.3322] | 0.4552 |
| log_mrpl30_cpm | 1.6936 | [1.1197, 2.5616] | 0.01258 |

Permutation p (perm_p_p_homalt): 0.47630473905218956

## scar ~ dosage_post + log_mrpl30_cpm (quasipoisson, n=25, dispersion=5.5621)

| term | RR/OR | 95% CI | p |
|---|---|---|---|
| dosage_post | 1.0295 | [0.6531, 1.6227] | 0.9005 |
| log_mrpl30_cpm | 1.6661 | [1.1016, 2.5199] | 0.0156 |

Permutation p (perm_p_dosage_post): 0.9082183563287343

## scar ~ p_het + p_homalt + mrpl30_snp_dosage (quasipoisson, n=25, dispersion=6.4638)

| term | RR/OR | 95% CI | p |
|---|---|---|---|
| p_het | 0.5898 | [0.0843, 4.1262] | 0.5948 |
| p_homalt | 1.184 | [0.2473, 5.6689] | 0.8326 |
| mrpl30_snp_dosage | 1.2194 | [0.8861, 1.6782] | 0.2234 |

Permutation p (perm_p_p_homalt): 0.8414317136572685

## scar ~ dosage_post + mrpl30_snp_dosage (quasipoisson, n=25, dispersion=6.409)

| term | RR/OR | 95% CI | p |
|---|---|---|---|
| dosage_post | 1.3952 | [0.7521, 2.5881] | 0.2908 |
| mrpl30_snp_dosage | 1.1966 | [0.875, 1.6364] | 0.2611 |

Permutation p (perm_p_dosage_post): 0.3215356928614277

## scar ~ dosage_post + mrpl30_snp_dosage + log_mrpl30_cpm (quasipoisson, n=25, dispersion=5.6778)

| term | RR/OR | 95% CI | p |
|---|---|---|---|
| dosage_post | 1.2213 | [0.6767, 2.2041] | 0.507 |
| mrpl30_snp_dosage | 1.1485 | [0.8554, 1.5422] | 0.357 |
| log_mrpl30_cpm | 1.6326 | [1.0714, 2.4876] | 0.02255 |

Permutation p (perm_p_dosage_post): 0.508498300339932

## scar ~ dosage_post + mrpl30_snp_dosage + log_mrpl30_cpm (NB) (nb, n=25, dispersion=0.108)

| term | RR/OR | 95% CI | p |
|---|---|---|---|
| dosage_post | 1.1419 | [0.7158, 1.8217] | 0.5777 |
| mrpl30_snp_dosage | 1.1164 | [0.861, 1.4474] | 0.4061 |
| log_mrpl30_cpm | 1.6634 | [1.1295, 2.4497] | 0.009972 |

## scar ~ mrpl30_snp_dosage (quasipoisson, n=25, dispersion=6.5576)

| term | RR/OR | 95% CI | p |
|---|---|---|---|
| mrpl30_snp_dosage | 1.0704 | [0.8371, 1.3687] | 0.5876 |

Permutation p (perm_p_mrpl30_snp_dosage): 0.5896820635872826

## scar ~ dosage_post + log_mrpl30_cpm + log_mitd1_cpm (quasipoisson, n=25, dispersion=5.8307)

| term | RR/OR | 95% CI | p |
|---|---|---|---|
| dosage_post | 1.0389 | [0.6514, 1.6567] | 0.8728 |
| log_mrpl30_cpm | 1.5681 | [0.9313, 2.6403] | 0.09058 |
| log_mitd1_cpm | 1.1048 | [0.6692, 1.8239] | 0.6967 |

## control ~ dosage_post (quasipoisson, n=25, dispersion=7.3451)

| term | RR/OR | 95% CI | p |
|---|---|---|---|
| dosage_post | 1.2638 | [0.8852, 1.8043] | 0.1975 |

Permutation p (perm_p_dosage_post): 0.20515896820635873

## control ~ p_het + p_homalt + log_mrpl30_cpm (quasipoisson, n=25, dispersion=5.2221)

| term | RR/OR | 95% CI | p |
|---|---|---|---|
| p_het | 1.2746 | [0.3296, 4.9287] | 0.7251 |
| p_homalt | 1.4442 | [0.4872, 4.2811] | 0.5073 |
| log_mrpl30_cpm | 1.66 | [1.271, 2.1679] | 0.0001986 |

## control ~ dosage_post + mrpl30_snp_dosage + log_mrpl30_cpm (quasipoisson, n=25, dispersion=5.1762)

| term | RR/OR | 95% CI | p |
|---|---|---|---|
| dosage_post | 1.237 | [0.8381, 1.826] | 0.2843 |
| mrpl30_snp_dosage | 1.0481 | [0.8662, 1.2682] | 0.6291 |
| log_mrpl30_cpm | 1.6504 | [1.2637, 2.1553] | 0.0002343 |

## both ~ dosage_post (quasipoisson, n=25, dispersion=1.3267)

| term | RR/OR | 95% CI | p |
|---|---|---|---|
| dosage_post | 0.7881 | [0.5251, 1.1827] | 0.2502 |

## other ~ dosage_post (quasipoisson, n=25, dispersion=25.076)

| term | RR/OR | 95% CI | p |
|---|---|---|---|
| dosage_post | 1.081 | [0.805, 1.4516] | 0.6045 |

## scar20 ~ dosage_post (quasipoisson, n=25, dispersion=0.6859)

| term | RR/OR | 95% CI | p |
|---|---|---|---|
| dosage_post | 0.8948 | [0.6398, 1.2514] | 0.5158 |

## scar_uniq ~ dosage_post (quasipoisson, n=25, dispersion=1.2742)

| term | RR/OR | 95% CI | p |
|---|---|---|---|
| dosage_post | 1.066 | [0.7798, 1.4572] | 0.6887 |

## scar_excl_IRF6 ~ dosage_post (quasipoisson, n=25, dispersion=2.6644)

| term | RR/OR | 95% CI | p |
|---|---|---|---|
| dosage_post | 1.1194 | [0.7703, 1.6268] | 0.5541 |

Permutation p (perm_p_dosage_post): 0.5828834233153369

## control_excl_GSTM3 ~ dosage_post (quasipoisson, n=25, dispersion=5.2737)

| term | RR/OR | 95% CI | p |
|---|---|---|---|
| dosage_post | 1.2931 | [0.9216, 1.8145] | 0.1369 |

## cuts_after_A_ALL ~ dosage_post (binomial logit) (quasibinomial, n=25, dispersion=4.4702)

| term | RR/OR | 95% CI | p |
|---|---|---|---|
| dosage_post | 1.0192 | [0.8478, 1.2253] | 0.8396 |

Fraction cuts after A overall: 0.2179

## cuts_after_A_otherboth ~ dosage_post (binomial logit) (quasibinomial, n=25, dispersion=5.3657)

| term | RR/OR | 95% CI | p |
|---|---|---|---|
| dosage_post | 1.0651 | [0.8416, 1.3479] | 0.5997 |

Fraction cuts after A overall: 0.2099

## cuts_after_A_scar ~ dosage_post (binomial logit) (quasibinomial, n=25, dispersion=1.2959)

| term | RR/OR | 95% CI | p |
|---|---|---|---|
| dosage_post | 0.7045 | [0.4763, 1.0421] | 0.07949 |

Fraction cuts after A overall: 0.1317

## scar ~ snp_MITD1_37_dosage (exploratory) (quasipoisson, n=25, dispersion=6.538)

| term | RR/OR | 95% CI | p |
|---|---|---|---|
| snp_MITD1_37_dosage | 1.0882 | [0.7504, 1.578] | 0.6558 |

## control ~ snp_MITD1_37_dosage (exploratory) (quasipoisson, n=25, dispersion=7.9468)

| term | RR/OR | 95% CI | p |
|---|---|---|---|
| snp_MITD1_37_dosage | 1.0172 | [0.7759, 1.3336] | 0.9017 |

## scar ~ snp_MITD1_1504_dosage (exploratory) (quasipoisson, n=25, dispersion=5.5264)

| term | RR/OR | 95% CI | p |
|---|---|---|---|
| snp_MITD1_1504_dosage | 1.4579 | [1.0322, 2.0592] | 0.03237 |

## control ~ snp_MITD1_1504_dosage (exploratory) (quasipoisson, n=25, dispersion=7.4574)

| term | RR/OR | 95% CI | p |
|---|---|---|---|
| snp_MITD1_1504_dosage | 1.2064 | [0.9196, 1.5827] | 0.1755 |

## scar ~ snp_MITD1_1734_dosage (exploratory) (quasipoisson, n=25, dispersion=6.1678)

| term | RR/OR | 95% CI | p |
|---|---|---|---|
| snp_MITD1_1734_dosage | 1.2411 | [0.911, 1.6906] | 0.1709 |

## control ~ snp_MITD1_1734_dosage (exploratory) (quasipoisson, n=25, dispersion=7.9116)

| term | RR/OR | 95% CI | p |
|---|---|---|---|
| snp_MITD1_1734_dosage | 1.0462 | [0.8251, 1.3265] | 0.7095 |

## scar ~ snp_MITD1_1771_dosage (exploratory) (quasipoisson, n=25, dispersion=6.2691)

| term | RR/OR | 95% CI | p |
|---|---|---|---|
| snp_MITD1_1771_dosage | 1.2948 | [0.8541, 1.9629] | 0.2236 |

## control ~ snp_MITD1_1771_dosage (exploratory) (quasipoisson, n=25, dispersion=7.6987)

| term | RR/OR | 95% CI | p |
|---|---|---|---|
| snp_MITD1_1771_dosage | 1.1543 | [0.8469, 1.5733] | 0.3638 |

## scar ~ snp_MITD1_2026_dosage (exploratory) (quasipoisson, n=25, dispersion=6.5504)

| term | RR/OR | 95% CI | p |
|---|---|---|---|
| snp_MITD1_2026_dosage | 1.0407 | [0.779, 1.3904] | 0.787 |

## control ~ snp_MITD1_2026_dosage (exploratory) (quasipoisson, n=25, dispersion=7.6702)

| term | RR/OR | 95% CI | p |
|---|---|---|---|
| snp_MITD1_2026_dosage | 1.1158 | [0.9031, 1.3786] | 0.3098 |

## scar ~ snp_MITD1_2028_dosage (exploratory) (quasipoisson, n=25, dispersion=6.5504)

| term | RR/OR | 95% CI | p |
|---|---|---|---|
| snp_MITD1_2028_dosage | 0.9609 | [0.7192, 1.2836] | 0.787 |

## control ~ snp_MITD1_2028_dosage (exploratory) (quasipoisson, n=25, dispersion=7.6702)

| term | RR/OR | 95% CI | p |
|---|---|---|---|
| snp_MITD1_2028_dosage | 0.8962 | [0.7254, 1.1073] | 0.3098 |

## scar ~ snp_MITD1_2074_dosage (exploratory) (quasipoisson, n=25, dispersion=6.5865)

| term | RR/OR | 95% CI | p |
|---|---|---|---|
| snp_MITD1_2074_dosage | 0.9933 | [0.7538, 1.3089] | 0.9617 |

## control ~ snp_MITD1_2074_dosage (exploratory) (quasipoisson, n=25, dispersion=7.6992)

| term | RR/OR | 95% CI | p |
|---|---|---|---|
| snp_MITD1_2074_dosage | 0.9105 | [0.7437, 1.1146] | 0.3636 |

## scar ~ snp_MITD1_2114_dosage (exploratory) (quasipoisson, n=25, dispersion=6.5938)

| term | RR/OR | 95% CI | p |
|---|---|---|---|
| snp_MITD1_2114_dosage | 1.008 | [0.765, 1.3282] | 0.9547 |

## control ~ snp_MITD1_2114_dosage (exploratory) (quasipoisson, n=25, dispersion=7.7717)

| term | RR/OR | 95% CI | p |
|---|---|---|---|
| snp_MITD1_2114_dosage | 0.9248 | [0.755, 1.1329] | 0.4503 |

## scar ~ snp_MITD1_2142_dosage (exploratory) (quasipoisson, n=25, dispersion=6.5917)

| term | RR/OR | 95% CI | p |
|---|---|---|---|
| snp_MITD1_2142_dosage | 1.0177 | [0.7655, 1.3531] | 0.9037 |

## control ~ snp_MITD1_2142_dosage (exploratory) (quasipoisson, n=25, dispersion=7.9103)

| term | RR/OR | 95% CI | p |
|---|---|---|---|
| snp_MITD1_2142_dosage | 0.9559 | [0.7741, 1.1805] | 0.6755 |

## scar ~ snp_MRPL30_999_dosage (exploratory) (quasipoisson, n=25, dispersion=6.5576)

| term | RR/OR | 95% CI | p |
|---|---|---|---|
| snp_MRPL30_999_dosage | 1.0704 | [0.8371, 1.3687] | 0.5876 |

## control ~ snp_MRPL30_999_dosage (exploratory) (quasipoisson, n=25, dispersion=7.9269)

| term | RR/OR | 95% CI | p |
|---|---|---|---|
| snp_MRPL30_999_dosage | 0.9757 | [0.8124, 1.1718] | 0.7922 |

## scar ~ snp_MRPL30_1545_dosage (exploratory) (quasipoisson, n=25, dispersion=6.3962)

| term | RR/OR | 95% CI | p |
|---|---|---|---|
| snp_MRPL30_1545_dosage | 1.2637 | [0.7751, 2.0603] | 0.3479 |

## control ~ snp_MRPL30_1545_dosage (exploratory) (quasipoisson, n=25, dispersion=7.8198)

| term | RR/OR | 95% CI | p |
|---|---|---|---|
| snp_MRPL30_1545_dosage | 1.1288 | [0.7821, 1.6291] | 0.5175 |

## scar ~ snp_MRPL30_1549_dosage (exploratory) (quasipoisson, n=25, dispersion=6.4512)

| term | RR/OR | 95% CI | p |
|---|---|---|---|
| snp_MRPL30_1549_dosage | 1.206 | [0.7479, 1.9446] | 0.4423 |

## control ~ snp_MRPL30_1549_dosage (exploratory) (quasipoisson, n=25, dispersion=7.8689)

| term | RR/OR | 95% CI | p |
|---|---|---|---|
| snp_MRPL30_1549_dosage | 1.0907 | [0.7627, 1.5599] | 0.6342 |

## scar ~ snp_MRPL30_1550_dosage (exploratory) (quasipoisson, n=25, dispersion=6.5927)

| term | RR/OR | 95% CI | p |
|---|---|---|---|
| snp_MRPL30_1550_dosage | 0.9748 | [0.5808, 1.6361] | 0.9231 |

## control ~ snp_MRPL30_1550_dosage (exploratory) (quasipoisson, n=25, dispersion=7.9057)

| term | RR/OR | 95% CI | p |
|---|---|---|---|
| snp_MRPL30_1550_dosage | 0.9174 | [0.63, 1.3358] | 0.6529 |

## scar ~ snp_MRPL30_4239_dosage (exploratory) (quasipoisson, n=25, dispersion=6.5052)

| term | RR/OR | 95% CI | p |
|---|---|---|---|
| snp_MRPL30_4239_dosage | 0.8801 | [0.6424, 1.2056] | 0.4262 |

## control ~ snp_MRPL30_4239_dosage (exploratory) (quasipoisson, n=25, dispersion=7.9628)

| term | RR/OR | 95% CI | p |
|---|---|---|---|
| snp_MRPL30_4239_dosage | 1.0517 | [0.8262, 1.3389] | 0.6822 |

