# BrightFold

BrightFold predicts how bright green fluorescent protein (GFP) stays after a single
amino-acid change. It is trained on the Sarkisyan et al. (2016) deep mutational scan of
GFP from *Aequorea victoria*, as distributed by ProteinGym. The repository contains the
full analysis (notebooks), the saved model and a small Streamlit app for trying mutations.

**In short:** on 214 held-out variants at 47 positions the model never saw during
training, its average error (MAE 0.318) was slightly lower than always guessing the
typical brightness (0.336), but the margin is small. Its clearer strength is ranking:
it flags likely-dim variants much better than chance (AUC 0.77).

## What it predicts

- **Input:** a position in GFP (3 to 237) and the amino acid it is changed to.
- **Output:** the predicted fluorescence score (`DMS_score`). Higher is brighter: a typical
  bright variant scores about 3.65, and a score below 2.5 counts as dim.

## Quick start

```bash
pip install -r requirements.txt
python -m streamlit run app.py
```

The app needs only `models/brightfold.joblib` (created at the end of
`notebooks/02_model.ipynb`) and `src/features.py`, not the data files. The saved model
loads reliably only with scikit-learn 1.9.1, which `requirements.txt` pins.

## Data

The data comes from [ProteinGym v1.3](https://zenodo.org/records/15293562) and is not
included in this repository. To rerun the notebooks, download two files into `data/`:

1. `DMS_substitutions.csv`: the reference table (it provides the GFP sequence).
2. `DMS_ProteinGym_substitutions.zip`: unzip it and copy `GFP_AEQVI_Sarkisyan_2016.csv`
   into `data/`.

Only the 1,084 single-substitution variants are used; the file also contains about
50,000 variants with several mutations.

The amino-acid property values are already written into `src/features.py`. To regenerate
them with `notebooks/amino_acids_properties.ipynb`, save the
[IMGT amino-acid table](https://imgt.org/IMGTeducation/Aide-memoire/_UK/aminoacids/abbreviation.html)
as `data/imgt_amino_acids.html`.

Then run the notebooks in order: `01_explore.ipynb`, `amino_acids_properties.ipynb`
(optional), `02_model.ipynb`.

## Project structure

```
Brightfold/
├── app.py                          Streamlit app
├── data/                           downloaded data (not in the repository)
├── models/brightfold.joblib        saved model, GFP sequence and feature columns
├── notebooks/
│   ├── 01_explore.ipynb            data exploration
│   ├── amino_acids_properties.ipynb   builds the amino-acid property table
│   └── 02_model.ipynb              split, baselines, model comparison, final test
├── reports/
│   ├── test_variants.csv           the 214 held-out test variants
│   └── test_scatter.png            predicted vs measured on the test set
├── src/
│   ├── data.py                     loads and checks the single mutants
│   └── features.py                 builds the feature table
└── requirements.txt
```

## Method

- **Split by position.** Variants were split 80/20 by position (`GroupShuffleSplit`, seed 42):
  870 training variants at 186 positions and 214 test variants at 47 positions. No test
  position appears in training, which is a harder and more honest test than a random split.
- **Validation.** All model choices used 5-fold `GroupKFold` cross-validation on the
  training set, grouped by position. The test set was used once, at the end.
- **Baselines.** Always predicting the training median or the training mean.
- **Metrics, chosen before modelling.** Mean absolute error (main metric), Spearman
  correlation (ranking) and AUC for telling dim (score below 2.5) from bright variants.
- **Features.** The original and new amino acid and two neighbours on each side (one-hot
  encoded), the relative position, and three amino-acid properties for the original and new
  amino acid and their change: hydropathy (Kyte & Doolittle 1982), volume (Zamyatnin 1972)
  and charge at pH 7 (IMGT charge classes, with histidine counted as +1).
- **Models.** Ridge regression and random forests (trained on squared or absolute error),
  compared over a small grid planned in advance.
- **Final model.** A random forest trained on absolute error (depth 4, at least 10 variants
  per leaf, 100 trees) using only the amino-acid properties and position. Its
  cross-validated MAE tied with the other absolute-error forests (within 0.02); it was chosen
  for the best Spearman correlation and the simplest input (10 columns).

## Results

| | MAE | Spearman | AUC (dim vs bright) |
|---|---|---|---|
| Final model, cross-validation | 0.285 | 0.262 | 0.759 |
| Final model, test set | 0.318 | 0.271 | 0.767 |
| Median baseline, cross-validation | 0.275 | n/a | n/a |
| Median baseline, test set | 0.336 | n/a | n/a |
| Mean baseline, test set | 0.393 | n/a | n/a |

Test set: 214 variants at 47 positions, 23 of them dim.

- **Average error:** about level with a constant guess (slightly worse in cross-validation,
  slightly better on the test set). About 92% of variants are bright and cluster near 3.65,
  so the median is a strong guess.
- **Ranking:** Spearman and AUC on the test set matched cross-validation, so the model does
  separate likely-dim from bright changes at positions it has not seen.
- **Cautious predictions:** the model rarely predicts below 2.5, even for truly dim
  variants. A lower prediction means "likely harmful", not an exact brightness.
- **Harder test set:** it had more dim variants (10.7%) than the training set (7.8%), which
  raised the error of every method.
- **Feature experiment:** adding amino-acid properties raised AUC for every random forest but
  made Ridge regression worse. For a linear model that already has one-hot letters, a
  letter's properties add no new information; they only change what the penalty favours.

![Predicted vs measured fluorescence on the test set](reports/test_scatter.png)

## Limitations

- One protein and one experiment, single amino-acid changes only, positions 3 to 237.
- No 3D structure or evolutionary information: the model knows the swap and the position,
  but not whether that position is buried, near the chromophore or conserved.
- A small test set (23 dim variants), so the AUC could shift with a different split.
- Predictions are compressed toward typical brightness.

## Possible next steps

- Features that describe the position, such as how buried it is in the 3D structure,
  its distance to the chromophore, or its conservation across related proteins.
- Training on the multi-mutation variants that do not involve any test position.

## Credits

- Data: ProteinGym (Notin et al., 2023), assay from Sarkisyan et al. (2016),
  "Local fitness landscape of the green fluorescent protein", *Nature* 533, 397-401.
- Amino-acid properties: IMGT Aide-memoire; Kyte & Doolittle (1982),
  *J. Mol. Biol.* 157, 105-132; Zamyatnin (1972).
