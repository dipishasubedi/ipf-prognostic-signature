# IPF Prognostic Signature

A 100-gene signature derived from lung lavage cells predicts survival in idiopathic pulmonary fibrosis better than the GAP index, the score clinics currently use. On two patient groups that played no part in building it, the signature reaches a concordance of 0.769 and 0.789 (0.5 would be chance), against 0.663 and 0.709 for the GAP on the same patients. Gene sets chosen at random and scored by the same procedure reach 0.618 and 0.634, and beat GAP in 18.2% and 7.2% of draws.

## Background

Idiopathic pulmonary fibrosis is progressive scarring of the lungs with no identified cause. Half of IPF patients die within three to five years of diagnosis. However, that figure covers a wide range, with some patients declining within months, while others remain stable for over a decade. Doctors cannot tell which at diagnosis, and it matters, because it determines when a patient goes on a transplant list and whether they are suitable for a drug trial.

The score clinics use now is the GAP index (Ley et al., 2012), which uses sex, age, and two breathing tests. Male sex counts one point and age counts up to two. The breathing tests are FVC, how much air a patient can force out, worth up to two points, and DLCO, how well oxygen crosses into the blood, worth up to three. The four add up to a score between 0 and 8, which sorts patients into stage I, II, or III. About 6% of stage I patients die within a year, compared with about 39% of stage III patients.

GAP measures how much lung a patient has already lost. How fast they are losing it carries information beyond that, which is why rate of FVC decline, rather than baseline FVC, is the primary endpoint in IPF drug trials. Gene expression has the potential to capture this rate by recording which genes a patient's lung cells have switched on.

Collecting those cells from a living patient requires a bronchoscopy, in which a doctor washes a section of the lung with saline and draws the fluid back out along with the cells suspended in it. This is called bronchoalveolar lavage, or BAL. The dataset used here, GSE70866, contains the gene expression of these cells for 176 IPF patients at three European centres, together with survival follow-up for each.

Many studies report gene signatures from BAL transcriptomes that predict survival in IPF, several of them derived from GSE70866 itself. Almost all evaluate their signature against chance or against a clinical score, rather than against randomly chosen genes scored by the same procedure. That comparison has been run in breast cancer, where in 2011, Venet, Dumont, and Detours tested 47 published signatures against random gene sets of identical size. They found that 28 performed no better than random, that 11 performed worse than the median random set, and that more than 90% of random signatures containing over 100 genes were themselves significant predictors of survival. The explanation is that a large fraction of the transcriptome in diseased tissue varies with severity, so almost any sufficiently large set of genes carries prognostic information. Subsequent studies have reported the same association between randomly selected genes and survival in several other cancer types, attributing it to the likelihood that any sufficiently large random set will contain proliferation-associated genes, whose expression reflects the rate of cell division and therefore how fast a tumour is growing.

The question is therefore not whether a signature predicts survival, which in diseased tissue is close to guaranteed, but whether it predicts survival better than a random set of genes of the same size.

Two studies have run this comparison in IPF. In 2021, Casanova and colleagues tested a 21-gene blood signature against 1,000 random sets of equal size. In 2026, Liu and colleagues evaluated a four-gene lavage signature against 2,000 random four-gene sets drawn from genes variable on both GSE70866 platforms, reporting that few of the 2,000 performed as well. While both studies ask whether their own signature beats random genes, neither asks how often random genes beat GAP. This analysis asks that question, along with two that do not appear to have been reported: how much of the predictive performance comes from fitting the weights rather than from selecting the genes, and how much it changes when the signature is made larger or smaller.

All the numbers that follow are concordance indices: the probability that, of two patients, the one who died first had the higher predicted risk. At 0.5, the predictions are no better than guessing.

![Study design](figures/study_design.png)

## Data and design

GSE70866 contains BAL cell gene expression for 176 IPF patients from three European centres, along with survival follow-up and 100 recorded deaths. Freiburg (n=62) is the derivation cohort, with Siena (n=50) and Leuven (n=64) held out. The assignment was made before any analysis was run, and no model was refitted outside Freiburg.

## Reproducing published results

The results that follow depend on correct parsing of the clinical fields, correct coding of survival and censoring, and a correctly applied multiple-testing correction. Therefore, two published findings were reproduced before any new analysis was carried out.

Across all 176 patients, GAP yields a hazard ratio of 1.40 per point (95% CI 1.24 to 1.57), a concordance index of 0.660, and a log-rank p of 1.1e-06 across stages. This is consistent with its published performance (Ley et al., 2012).

![Survival by GAP stage](figures/km_gap.png)

The genome-wide Cox screen in Freiburg, adjusted for age and sex, identifies 1,589 genes significant at FDR<0.05, against a published figure of 1,582 for this dataset. The seven-gene difference is most plausibly explained by the rule used to collapse multiple probes onto a single gene. Liu et al. collapsed by median where this screen uses the highest mean, so conventions do differ between groups, but the rule used in the original analysis has not been checked.

## Signature derivation and validation

Selecting 100 genes from 20,189 in a cohort of 62 will produce associations whether or not any are real. The resulting signature was therefore tested only in Siena and Leuven, neither of which contributed to its construction.

In Freiburg, the 100 genes most strongly associated with survival were selected, retaining only the direction of each association. That is, whether higher expression is associated with higher or with lower risk. Coefficient magnitudes were discarded because they are fitted to the noise of a 62-patient cohort and transfer poorly, particularly between array versions. Each gene is z-scored within its own cohort and multiplied by its direction. A patient's score is the mean of the 100 values. Standardising within each cohort prevents a validation cohort from influencing its own result.

Splitting each held-out cohort into thirds by score:

![Signature risk groups, Siena](figures/km_signature_siena.png)

![Signature risk groups, Leuven](figures/km_signature_leuven.png)

The concordance index is 0.769 in Siena and 0.789 in Leuven. The derivation cohort returns 0.794, but since the genes were selected there, that figure reflects the selection rather than out-of-sample performance.

## Comparison with the GAP index

GAP uses four measurements already collected in routine pulmonary care, whereas a BAL transcriptome requires a bronchoscopy and a microarray. On the same patients GAP reaches 0.663 in Siena and 0.709 in Leuven, placing the signature 0.106 and 0.080 above it. In a joint model the signature remains significant in both cohorts, with hazard ratios of 1.84 and 2.89 per standard deviation (p=0.00027 and p=0.000066), while GAP does not (p=0.107 and p=0.281).

GAP's non-significance in those models is a limitation of sample size rather than evidence that GAP is uninformative. Its joint-model hazard ratios are 1.24 and 1.18, and effects that small cannot be resolved in cohorts of fifty to sixty-four patients. Adding GAP to the signature also gains only 0.016 and 0.017 of concordance, which at this sample size is indistinguishable from zero.

Both the signature and GAP reflect disease severity and could therefore be redundant. The two correlate at r=0.406 in Leuven, corresponding to approximately 16% shared variance. Part of the remaining independence is structural rather than biological, since the screen was adjusted for age and sex, two of GAP's four components.

## The random-signature null

One thousand random 100-gene sets were drawn genome-wide in Siena and 10,000 in Leuven. Each was assigned its Freiburg-derived directions and scored by the procedure applied to the signature itself, so that gene selection is the only variable under test.

![Random-signature null, Siena](figures/null_distribution.png)

![Random-signature null, Leuven](figures/null_distribution_leuven.png)

No random set of the 1,000 drawn in Siena exceeded the signature, giving p=0.001, and five of 10,000 did so in Leuven, giving p=0.0006.

Random gene sets reach a median concordance of 0.618 in Siena and 0.634 in Leuven, against 0.663 and 0.709 for GAP. They exceed GAP in 18.2% of draws in Siena and 7.2% in Leuven, because GAP performs better in Leuven than in Siena. The informative comparison is therefore against the distribution of random gene sets rather than against GAP.

## Decomposition of predictive performance

The procedure has two components that are usually reported as a single model: which genes enter the score, and the direction assigned to each.

![Contribution of each step](figures/ladder.png)

In Siena, random genes scored with random directions reach 0.497, which is chance. The scoring procedure therefore contributes nothing in the absence of gene selection and direction fitting. Fitting directions in Freiburg and applying them to randomly selected genes adds 0.121. Restricting the gene set to the 100 highest-ranked of the 20,189 screened adds a further 0.151. Direction fitting alone, with no gene selection, reaches 0.618 against 0.663 for GAP.

## Sensitivity to signature size

The choice of 100 genes was fixed before any held-out cohort was examined. The analysis was repeated afterwards at 10, 20, 50, 200, 500, and 1,000 genes.

![Concordance against signature size](figures/signature_size.png)

Concordance in Leuven stays between 0.765 and 0.793. Ten genes give 0.765 and a thousand give 0.779. The difference of 0.014 is smaller than the difference between the two validation cohorts.

## Methods

**Cohorts:** (`01_create_patient_table.py`) Cohort roles were assigned before analysis occurred. Freiburg (n=62) served as the derivation cohort. Siena (n=50) and Leuven (n=64) were intentionally held out and examined only after the signature was fixed. The endpoint was overall survival measured from the date of bronchoalveolar lavage. Across all 176 patients, there were 100 deaths and 76 censored observations.

**Probe Mapping:** (`02_read_in_data.py`–`04_genes_collapsed.py`) Probes were mapped to gene symbols using the platform annotations for GPL14550 and GPL17077. Where a gene had several probes, the one with the highest mean expression across samples was kept.

**GAP index:** (`05_gap_stages_and_cox_model.py`) GAP was computed from sex, age, FVC% predicted, and DLCO% predicted as specified in Ley et al. (2012).

**Gene screen:** (`06_Freiburg_cox_model.py`) A Cox proportional hazards model was fitted for each gene in Freiburg, adjusted for age and sex. Genes were z-scored first so the coefficients could be compared. The 20,189 p-values were then corrected with Benjamini-Hochberg.

**Signature:** (`07_siena_validation.py`, `08_leuven_validation.py`) The 100 genes with the smallest p-values formed the signature. Only the sign of each Freiburg coefficient was kept. Every gene was then z-scored within its own cohort, using that cohort's mean and standard deviation. Each z-score was multiplied by its gene's sign, and a patient's score was the mean of the 100 values. No outcome information from a validation cohort entered its scoring.

**Null distributions:** (`07_siena_validation.py`, `08_leuven_validation.py`) Null gene sets were drawn at random from all 20,189 genes. Each set was the same size as the signature and was scored with the directions fitted in Freiburg. In Siena 1,000 sets were drawn, and in Leuven 10,000. A second null assigned the directions at random too. That tests whether the scoring procedure produces signal on its own. Permutation p-values were calculated as (k+1)/(n+1), where k is the number of null sets reaching or exceeding the observed concordance and n is the number of sets drawn.

**Survival analysis:** (`08_leuven_validation.py`, `10_figures.py`) Harrell's concordance index was used throughout. A joint model containing the score and GAP was fitted in each validation cohort. Patients were split into tertiles by score, and the Kaplan-Meier curves were compared with a log-rank test. The proportional hazards assumption was checked with the Schoenfeld residual test. All models were fitted with lifelines.

## Limitations

**Sample size:** The validation cohorts have 50 and 64 patients. In Siena, random genes with random directions reached 0.62 in 5% of draws, which is 0.12 above chance. Differences smaller than about 0.1 in concordance cannot be told apart at this sample size.

**Missing clinical data:** GSE70866 records no lung transplants, no transplant-free survival, and no waiting-list status. A patient who received a transplant is treated here as an ordinary censored observation. In IPF the sickest patients are the ones referred for transplant, so that censoring is not independent of risk. The concordance estimates and the hazard ratios are both affected, in a direction this analysis cannot determine. The metadata also records no exposure to nintedanib or pirfenidone, so treated and untreated patients cannot be separated.

**Array platforms:** Leuven was measured on GPL17077 and Freiburg on GPL14550. These are two versions of the same Agilent design, and all 100 signature genes mapped between them without loss. The validation is held out by patient but not by measurement technology. Nothing here shows whether the signature would work on another manufacturer's array or on RNA sequencing. The null comparisons are unaffected, since the random sets and the signature are scored on the same arrays within each cohort.

**Cohort assignment:** Freiburg was fixed as the derivation cohort before anything was run, but the screen has not been repeated with Siena or Leuven in that role.

**Proportional hazards:** The Schoenfeld residual test found no violation in Leuven. That test has little power at this sample size, so no violation being detected is not the same as the assumption holding.

**Gene-level claims:** Random gene sets reach a median concordance of 0.618 and 0.634, so most of the performance does not depend on which genes were picked. A biological explanation of these particular 100 would fit a random set of the same size about as well.

**Prior work:** The random-signature critique comes from Venet et al. (2011), GAP has been benchmarked on this dataset before, and random-signature benchmarking has already been done on IPF signatures in blood and in lavage. None of the methods here are new. The claim that three quantities are unreported elsewhere rests on a literature search and may have missed relevant work.

## Reproducing

```
pip install -r requirements.txt
```

Download both series matrices from [GSE70866](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE70866) into the project folder and run the scripts in numeric order. 06_Freiburg_cox_model.py takes about ten minutes. The expression matrices and platform annotations are gitignored, and the scripts regenerate them.

## References

Casanova NG, Zhou T, Gonzalez-Garay M, et al. MicroRNA and protein-coding gene expression analysis in idiopathic pulmonary fibrosis yields novel biomarker signatures associated to survival. _Transl Res._ 2021;228:1–12. doi:10.1016/j.trsl.2020.07.009

Ley B, Ryerson CJ, Vittinghoff E, et al. A multidimensional index and staging system for idiopathic pulmonary fibrosis. _Ann Intern Med._ 2012;156(10):684–691. doi:10.7326/0003-4819-156-10-201205150-00004

Liu H, Yang M, Huang Y. A bronchoalveolar lavage GAS6/TAM-SPP1 transcriptional program associated with observed mortality in idiopathic pulmonary fibrosis: a biologically guided reanalysis of existing public cohorts. _Research Square._ Preprint posted August 28, 2026. doi:10.21203/rs.3.rs-10465602/v1

Prasse A, Binder H, Schupp JC, et al. BAL cell gene expression is indicative of outcome and airway basal cell involvement in idiopathic pulmonary fibrosis. _Am J Respir Crit Care Med._ 2019;199(5):622–630. doi:10.1164/rccm.201712-2551OC

Venet D, Dumont JE, Detours V. Most random gene expression signatures are significantly associated with breast cancer outcome. _PLoS Comput Biol._ 2011;7(10):e1002240. doi:10.1371/journal.pcbi.1002240
