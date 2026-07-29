# Figure integrity audit

Cross-check of all six main figures against the underlying data, 2026-07-28.
Companion to the FDR dedup-key correction (see header of `R/10-fdr.R`).

Figures live in `main_figures/inkscape_figures/final_exports/`.

---

## Figure 1: one text error

Everything in the figure verifies:

- Panel 1c cohort counts: siblings 44 / 38, delivery place 16 / 76, exact match to metadata
- Panel 1d: all ten sample sizes match, sum to 862
- Methods' "21% home births among vaginal deliveries" = 16/75 = 21.3% ✓
- Panel 1g axis showing 51 (not 52) is consistent with the excluded sample noted in the legend
- Panel 1h n=52 ✓ (`mom_serum_T0_vs_mom_serum_T2`, n_paired = 52)

Five of six peptide-count means in the Results text match to the decimal. One does not:

```
text: "cord blood ... comparable to maternal blood at birth (1,034 +/- 425 vs. 950 +/- 328)"

  cord blood I_B      1034.2 +/- 424.6   <- correct
  maternal M_B        1046.7 +/- 379.6   <- the actual M_B value
  maternal M_P12       949.6 +/- 328.4   <- what "950 +/- 328" actually is
```

**The text quotes M_P12 (pregnancy week 12) where it says "at birth".** The correct
number strengthens the claim: 1,034 vs 1,047 is more "comparable" than 1,034 vs 950.

---

## Figure 2: two errors

Panels 2d/e/f were identified unambiguously: their inset boxes (930 / 955 / 1072
independent tests, plus the directional raw and BH counts) reproduce exactly from:

| panel | comparison | n_paired |
|---|---|---|
| 2d | `mom_serum_T2_vs_kid_serum_T2` | 58 |
| 2e | `kid_serum_T2_vs_kid_serum_T6` | 60 |
| 2f | `kid_serum_T2_vs_kid_serum_T8` | 65 |

1. **The legend for 2d–f is wrong.** It reads *"maternal versus infant samples at
   birth (d), M3 (e), and M12 (f)"*. Only (d) is maternal-vs-infant. The axes on
   (e) and (f) read "infants at birth (I_B)" vs "infants at month 3 / month 12";
   these are longitudinal infant comparisons. The panels are right; the legend is wrong.

2. **Panel 2d shows n=61 on both axes.** M_B has 92 samples, I_B has 66, paired = 58,
   which is what panel 2a and the DELTA table both use. 61 matches nothing computable.
   Panels 2e/2f correctly show their paired counts (60, 65).

3. Results text says *"Fig. 2e, n = 61"*; the figure says 60.

All 12 antigen groups in the 2d–f legend survive the FDR correction.

---

## Figure 3: clean

All six panel sizes (49, 19, 18, 51, 72, 85) match. All three inset boxes reproduce
exactly. Only the FDR values change.

Minor: "Brugia malyi" in panel 3g should be "Brugia malayi".

---

## Figure 4: honest, but Methods disagree

Panel 4d's table reproduces exactly:

```
raw sig  : 6 + 5 + 15 + 15 = 41
BH  sig  : 0 + 0 +  0 +  1 =  1
species  : 67 + 91 + 93 + 97 = 348 tests
```

Panel 4e shows one asterisk (*Blautia faecis*, combined), consistent with the single
BH hit. **Unaffected by the dedup fix**: `R/21-alex-fdr.R` never deduplicated.

Two open issues:

- Methods say *"26 flagellin-producing species ... 92 additional association tests"*.
  26 is the number of species **displayed** in 4e; the figure says 67–97 species tested
  and 348 tests.
- `R/21-alex-fdr.R:112` applies one BH pass across all 101 comparisons pooled. The
  Methods state per-comparison families. Pooled gives 1 significant hit;
  per-comparison would give 36. Pooling is arguably the better statistical choice for
  a 92-test screen, but the Methods sentence does not describe it.

---

## Figure 5: one text error

Panel 5c matches the text exactly (1452 cereal / 980 wheat / 312 legume / 285 milk;
bar percentages sum to 100). Panel 5d's infant counts (66, 120, 126) are all correct.
Unaffected by the FDR correction (logistic-regression path).

**The text says *"Among milk proteins ... (Fig. 5b, second panel from left)"*: milk
proteins is the third panel; the second is legumes.**

Minor:
- 5d's legend mentions "maternal and cord blood clusters" but no maternal panel is shown
- the text's glutenin range "8–32%" falls partly below 5e's colour scale, which starts at 20%

---

## Figure 6: column transposition

**Panel 6a's M3 and M12 columns are transposed.** Every number reproduces from the
data, but only under the mapping `T6 -> M12, T8 -> M3`:

```
mapping T6=M3, T8=M12  -> cells matching figure:  7 / 21   (only the B column)
mapping T6=M12, T8=M3  -> cells matching figure: 21 / 21
```

The correct mapping is `T6 = M3`, `T8 = M12`, established four independent ways:

- Sample sizes: `kid_serum_T6_feeding` = 56/40 (panel 6c, month 3);
  `kid_serum_T8_feeding` = 59/41 (panel 6d, month 12)
- Methods: *"n = 56 breastfed versus n = 40 mixed-fed at 3 months and n = 59 versus n = 41 at 12 months"*
- The code: `R/17-sankey-summary.R:392`, `R/02-qc_counts.R:180`, `R/27-richness.R:156`
  all use `T6="M3", T8="M12"`
- **Panel 6b contradicts 6a in the same figure**: 6b puts the milk/pig asterisks at
  I_M3 (the 18-hit result = T6) and the *S. aureus* asterisk at I_M12 (the 2-hit
  result = T8). Panel 6b is correct.

As published, 6a reports 18 BH-significant feeding tests at M12 and 1 at M3. It is the
reverse. It also puts the 2 significant sibling tests at M3 instead of M12. This
contradicts panels 6b–6e and the Results text.

Root cause: all generated files are keyed `T2/T6/T8` and none carries `B/M3/M12`
headers. The table was assembled by hand and the last two columns went in the wrong
order. Both the unique-test counts and the nominal|BH counts moved together, so it is
one clean column swap.

**Panel 6e** has the same confusion in its axis labels: prose reads "at month 12"
(correct, n=43/38) but the variable tags read `(I_M3_siblings)` / `(I_M3_onlychild)`.
Should be `I_M12`.

### Corrected panel 6a

Right timepoints *and* the peptide-set key:

| Variable | B | M3 | M12 | B | M3 | M12 |
|---|---|---|---|---|---|---|
| | *No. of unique tests* | | | *nominal \| BH-significant* | | |
| 1. Feeding mode | 1414 | 1321 | 1424 | 74\|0 | **64\|16** | 40\|1 |
| 2. Delivery mode | 1475 | 1411 | 1505 | 29\|1 | 81\|0 | 45\|0 |
| 3. Siblings | 1327 | 1267 | 1354 | 30\|0 | 21\|0 | **44\|2** |
| 4. Maternal smoking | 1301 | 1232 | 1272 | 29\|0 | 66\|0 | 32\|0 |
| 5. Prematurity | 1516 | 1413 | 1512 | 14\|0 | 46\|0 | 19\|0 |
| 6. Delivery place | 1369 | 1316 | 1400 | 26\|0 | 27\|0 | 30\|0 |
| 7. Infant sex | 1516 | 1413 | 1512 | 21\|0 | 29\|0 | 57\|0 |

Sanity check: prematurity and infant sex have identical unique-test counts because
they partition the *same* samples, so they share a peptide universe. Verified the two
key tables are identical across all 2,411 strata. Under the old key they read 847 vs
956 for the same samples, itself a symptom of keying on the statistic rather than the
hypothesis.

---

## Inset values that change from the FDR correction

| Panel | independent tests | BH sig (+/-) |
|---|---|---|
| 2d | 930 -> 1583 | 0/0 -> 0/0 |
| 2e | 955 -> 1565 | 623/12 -> 587/11 |
| 2f | 1072 -> 1677 | 430/54 -> 395/53 |
| 3d | 1085 -> 1871 | 0/0 -> 0/0 |
| 3e | 1192 -> 1926 | 689/0 -> 649/0 |
| 3f | 1222 -> 1842 | 982/2 -> 951/2 |
| 6a | all 21 cells ~1.7x | feeding M3 18 -> 16 |

---

## Summary table

| Figure | Finding | Cause |
|---|---|---|
| 6a | M3/M12 columns transposed | manual assembly |
| 6e | axis tags `I_M3_*` should be `I_M12_*` | same |
| 2 | legend d–f says "maternal vs infant"; e/f are infant-vs-infant | legend text |
| 2d | n=61 should be 58 | figure + text |
| 1e | "950 +/- 328" is M_P12, not M_B | text |
| 5 | "second panel from left" should be third | text |
| 2d–f, 3d–f, 6a | inset counts change | FDR correction |
| 4 | Methods species/test counts != figure | Methods text |

### Also outstanding (from the earlier FDR work)

- **Maternal smoking is not BH-significant anywhere.** All four smoking comparisons
  give 0 hits at q<0.1 under both the old and new key (min q = 0.178). The sentence
  *"After multiple testing correction, feeding mode, siblings, and maternal smoking
  history remained significantly associated"* needs smoking moved to the
  nominal-significance paragraph.
- Fig 6e: only *Staphylococcaceae* / *S. aureus* clear q<0.1; *S. pneumoniae*,
  *C. perfringens* and rhinovirus are nominal only. The text attaches "significantly"
  only to *S. aureus*, so it reads correctly, but it sits inside the post-correction
  paragraph and could be misread.

---

## Not verified

- The 4,582 / 1,815 dynamic antigens and 494 / 77 food antigens: these come from the
  logistic-regression path and live in Tables S3/S5, which are not in the repo.
- `sup_fig5` and `sup_fig6` (present in `final_exports`, not audited).
