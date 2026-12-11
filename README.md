# ALPAR - Automated Learning Pipeline for Antimicrobial Resistance

Automated Learning Pipeline for Antimicrobial Resistance

![Pipeline](docs/imgs/ALPAR_Updated_Flowchart.png?raw=true "Pipeline")

## Installation

Single-Reference AMR is installable from [conda](https://anaconda.org/kalininalab/ALPAR) using [mamba](https://mamba.readthedocs.io/en/latest/installation.html#existing-conda-install>):

> **Note:** conda 26.x has a bug that prevents creating environments with pip packages; use conda 24.11. ALPAR supports Python 3.12 and 3.13.

To install it into the new environment:

`````shell
mamba create -n alpar -c conda-forge -c kalininalab -c bioconda -c etetoolkit alpar
conda activate alpar
`````

Or to install it into the already existing environment:

`````shell
mamba install -c conda-forge -c kalininalab -c bioconda -c etetoolkit alpar
`````

## Tool Environments

The `alpar` environment only contains the ALPAR package itself. Each external tool runs in its own conda environment, defined in `sr_amr/envs/`. These are created automatically on first use (`conda env create`) and ALPAR re-runs the relevant step inside them with `conda run`, so you do not need to install the tools yourself.

| Environment | Used by | Key pinned versions |
| --- | --- | --- |
| `alpar-snippy` | variant calling | snippy 4.6.0 |
| `alpar-prokka` | annotation | prokka 1.14.6, perl-xml-simple |
| `alpar-bakta` | annotation | bakta 1.12.0, diamond 2.1.25 |
| `alpar-panaroo` | gene presence-absence | panaroo 1.6.0 |
| `alpar-cd-hit` | gene presence-absence | cd-hit 4.8.1 |
| `alpar-mashtree` | `phylogenetic_tree` | mashtree 1.4.6, mash 2.3 |
| `alpar-panacota` | `panacota` | PanACoTA 1.4.0, prokka 1.14.6, Python 3.7 |
| `alpar-pyseer` | `gwas` | pyseer 1.4.0 |
| `alpar-prps` | `prps` | ete3 3.1.3 |
| `alpar-ml` | `ml` | scikit-learn 1.8.0, xgboost 3.2.0 |
| `alpar-datasail` | train/test splitting | datasail 1.3.0 |

Notes:
- Versions are pinned so results do not change between rebuilds. To rebuild an environment, remove it (`conda env remove -n alpar-prokka`) and run ALPAR again.
- Use conda 24.11; conda 26.x cannot create environments containing pip packages.
- The main `alpar` environment must use Python 3.12 or 3.13. `alpar-panacota` runs Python 3.7 and cannot read pickle protocol 5 files written by Python 3.14.

## Example Files

Example files can be downloaded from:

[Example files](https://www.bv-brc.org/)

## Automatic Pipeline

From genomic files, creates binary mutation and phenotype tables, applies thresholds, creates phylogenetic tree, conducts GWAS analysis, calculates PRPS score and trains machine learning models with conducting feature importance analysis and splitting data aginst information leakage with [DataSAIL](https://github.com/kalininalab/DataSAIL) against all the given antibiotics.

- Input, `-i`: Path of folder that have structure: input_folder -> antibiotic -> [Resistant, Susceptible]

    `````shell
    📦input_folder
    ┣ 📂antibiotic1
    ┃ ┣ 📂Resistant
    ┃ ┃ ┣ 📜fasta1.fna
    ┃ ┃ ┗ 📜fasta2.fna
    ┃ ┃ ┗ ...
    ┃ ┗ 📂Susceptible
    ┃ ┃ ┣ 📜fasta3.fna
    ┃ ┃ ┗ 📜fasta4.fna
    ┃ ┃ ┗ ...
    ┗ 📂antibiotic2
    ┃ ┣ 📂Resistant
    ┃ ┃ ┣ 📜fasta2.fna
    ┃ ┃ ┗ 📜fasta5.fna
    ┃ ┃ ┗ ...
    ┃ ┗ 📂Susceptible
    ┃ ┃ ┣ 📜fasta2.fna
    ┃ ┃ ┗ 📜fasta3.fna
    ┃ ┃ ┗ ...
    ┗ 📂...
    `````

- Output, `-o`: Output folder path, where the output will be stored. If path exist, `--overwrite` option can be used to overwrite existing output.

- Reference, `--reference`: Reference file path, accepted file formats are: `.gbk .gbff`

- Custom database (Optional), `--custom_database`: Fasta file path for protein database creation, can be downloaded from [UniProt](https://www.uniprot.org/) accepted file formats are: `.fasta`

Basic usage:
`````shell
alpar automatix -i example/example_files/ -o example/example_output/ --reference example/reference.gbff
`````

## Create Binary Tables

From genomic files, creates binary mutation and phenotype tables

- Input, `-i`: Path of file that contains path of genomic fasta files per line or path of folder that have structure: input_folder -> antibiotic -> [Resistant, Susceptible]

    `````shell
    📦input_folder
    ┣ 📂antibiotic1
    ┃ ┣ 📂Resistant
    ┃ ┃ ┣ 📜fasta1.fna
    ┃ ┃ ┗ 📜fasta2.fna
    ┃ ┃ ┗ ...
    ┃ ┗ 📂Susceptible
    ┃ ┃ ┣ 📜fasta3.fna
    ┃ ┃ ┗ 📜fasta4.fna
    ┃ ┃ ┗ ...
    ┗ 📂antibiotic2
    ┃ ┣ 📂Resistant
    ┃ ┃ ┣ 📜fasta2.fna
    ┃ ┃ ┗ 📜fasta5.fna
    ┃ ┃ ┗ ...
    ┃ ┗ 📂Susceptible
    ┃ ┃ ┣ 📜fasta2.fna
    ┃ ┃ ┗ 📜fasta3.fna
    ┃ ┃ ┗ ...
    ┗ 📂...
    `````

- Output, `-o`: Output folder path, where the output will be stored. If path exist, `--overwrite` option can be used to overwrite existing output.

- Reference, `--reference`: Reference file path, accepted file formats are: `.gbk .gbff`

- Custom database (Optional), `--custom_database`: Fasta file path for protein database creation, can be downloaded from [UniProt](https://www.uniprot.org/) accepted file formats are: `.fasta`

- Creation of phenotype table (Optional):
    - `--create_phenotype_from_folder` should be used
    - Genomes_folder_path should have a structure: input_folder -> antibiotic -> [Resistant, Susceptible] -> genomic fasta files

    `````shell
    📦input_folder
    ┣ 📂antibiotic1
    ┃ ┣ 📂Resistant
    ┃ ┃ ┣ 📜fasta1.fna
    ┃ ┃ ┗ 📜fasta2.fna
    ┃ ┃ ┗ ...
    ┃ ┗ 📂Susceptible
    ┃ ┃ ┣ 📜fasta3.fna
    ┃ ┃ ┗ 📜fasta4.fna
    ┃ ┃ ┗ ...
    ┗ 📂antibiotic2
    ┃ ┣ 📂Resistant
    ┃ ┃ ┣ 📜fasta2.fna
    ┃ ┃ ┗ 📜fasta5.fna
    ┃ ┃ ┗ ...
    ┃ ┗ 📂Susceptible
    ┃ ┃ ┣ 📜fasta2.fna
    ┃ ┃ ┗ 📜fasta3.fna
    ┃ ┃ ┗ ...
    ┗ 📂...
    `````

Basic usage:
`````shell
alpar create_binary_tables -i example/example_files/ -o example/example_output/ --reference example/reference.gbff
`````

## Binary Table Threshold

Applies threshold to binary mutation table, and drops columns that has less than threshold percentage, useful to reduce sequencing errors in the data.

- Input, `-i`: Binary mutation table path

- Output, `-o`: Output folder path, where the output will be stored. If path exist, `--overwrite` option can be used to overwrite existing output.

- Threshold percentage, `--threshold_percentage`: Threshold percentage value to be used to drop columns. If column sum is less than this value, columns will be deleted from table

Basic usage:
`````shell
alpar binary_tables_threshold -i example/example_output/binary_mutation_table.tsv -o example/example_output/ 
`````

## Phylogenetic Tree

Runs Phylogeny pipeline to create phylogenetic tree. (Alignment free)

- Input, `-i`: Text file that contains path of each strain per line. It can be found in create_binary_tables output path as `strains.txt`

- Output, `-o`: Output folder path, where the output will be stored. If path exist, `--overwrite` option can be used to overwrite existing output.

- Random names dictionary path, `--random_names_dict`: Random names text file path. If not provided, strain's original names will be used for phylogenetic tree

Basic usage:
`````shell
alpar phylogenetic_tree -i example/example_output/strains.txt -o example/example_output/ --random_names_dict example/example_output/random_names.txt 
`````

## Panacota

Runs PanACoTA pipeline to create phylogenetic tree. (Alignment based)

- Input, `-i`: Text file that contains path of each strain per line. It can be found in create_binary_tables output path as `strains.txt`

- Output, `-o`: Output folder path, where the output will be stored. If path exist, `--overwrite` option can be used to overwrite existing output.

- Random names dictionary path, `--random_names_dict`: Random names text file path. If not provided, strain's original names will be used for phylogenetic tree

Basic usage:
`````shell
alpar panacota -i example/example_output/strains.txt -o example/example_output/
`````

## GWAS

Runs GWAS analysis to detect important mutations in the data.

- Input, `-i`:  Binary mutation table path that is created via create_binary_tables command, can be found in create_binary_tables output path as `binary_mutation_table_with_gene_presence_absence.tsv` or `binary_mutation_table.tsv` or if threshold applied, can be found in binary_table_threshold output path as `binary_mutation_table_threshold_*_percent.tsv`

- Phenotype, `-p`:  Binary phenotype table path,  can be found in create_binary_tables output path as `phenotype_table.tsv` if `--create_phenotype_from_folder` is used. Can also created manually and used.

- Tree, `-t` : Phylogenetic tree path, can be found in panacota output path as `phylogenetic_tree.newick` or phylogeny output path as `phylogenetic_tree.tree`

- Output, `-o`: Output folder path, where the output will be stored. If path exist, `--overwrite` option can be used to overwrite existing output.

Basic usage:
`````shell
alpar gwas -i example/example_output/binary_mutation_table_with_gene_presence_absence.tsv -p example/example_output/phenotype_table.tsv -t example/example_output/phylogeny/phylogenetic_tree.tree -o example_output/
`````

## PRPS

Runs PRPS (Phylogeny-Related Parallelism Score) to detect the mutations are more likely associated with phylogeny rather than antimicrobial resistance.

- Input, `-i`:  Binary mutation table path that is created via create_binary_tables command, can be found in create_binary_tables output path as `binary_mutation_table.tsv` or if threshold applied, can be found in binary_table_threshold output path as `binary_mutation_table_threshold_*_percent.tsv`

- Tree, `-t` : Phylogenetic tree path, can be found in panacota output path as `phylogenetic_tree.newick` or phylogeny output path as `phylogenetic_tree.tree`

- Output, `-o`: Output folder path, where the output will be stored. If path exist, `--overwrite` option can be used to overwrite existing output.

Basic usage:
`````shell
alpar prps -i example/example_output/binary_mutation_table.tsv -t example/example_output/phylogeny/phylogenetic_tree.tree -o example_output/
`````

## ML

Trains machine learning models with classification algorithms on the data and optimizes.
<br>
Available Classification algorithms: Random Forest, Support Vector Machine and Gradient Boosting

- Input, `-i`:  Binary mutation table path that is created via create_binary_tables command, can be found in create_binary_tables output path as `binary_mutation_table_with_gene_presence_absence.tsv` or `binary_mutation_table.tsv`

- Phenotype, `-p`:  Binary phenotype table path,  can be found in create_binary_tables output path as `phenotype_table.tsv` if `--create_phenotype_from_folder` is used. Can also created manually and used.

- Output, `-o`: Output folder path, where the output will be stored. If path exist, `--overwrite` option can be used to overwrite existing output.

- Antibiotic, `-a`: Antibiotic name that model will be trained. Should match the name with column that represents phenotype in binary phenotype table

- Optional arguments:
    - Machine learning algorithm, `--ml_algorithm`: Classification algorithm to be used, available selections: [rf, svm, gb]
    - Resampling strategy, `--resampling_strategy`: Resampling strategy to be used, available selections: [holdout, cv]
    - Parameter optimization, `--parameter_optimization`: Parameter optimization for model with autosklearn (https://automl.github.io/auto-sklearn/master/index.html)
    - Save model, `--save_model`: Save model
    - Feature importance analysis, `--feature_importance_analysis`: Analyze important features in the model with gini importance (for RF & GB) or permutation importance (for SVM, RF and GB)
    - Datasail, `--sail`: Splits data into training, validation and test sets against information leakage to train better models. Parameters are selected on the validation set (`--validation_split`, default 0.10) and the test set (`--test_train_split`, default 0.10) is only used for the final evaluation. If DataSAIL cannot split the data, it is retried with more relaxed epsilon/delta values (and without stratification if `--sail_stratify` was used); if that also fails, a random split is used and a warning is printed (attempts are logged in `datasail/datasail_attempts.log`). Requires text file that contains path of each strain per line. It can be found in create_binary_tables output path as `strains.txt` 
    - Task, `--task`: `classification` (default) for binary 0/1 phenotypes or `regression` for continuous phenotypes such as MIC values, see [Regression (MIC values)](#regression-mic-values)
    - Protein report, `--reference_genbank` / `--no_protein_report`: after feature importance analysis an interactive HTML report is created, see [Protein Report](#protein-report)

    More optional arguments can be found in help page: 
    `````shell
    python alpar/sr_amr.py ml -h
    `````

Basic usage:
`````shell
alpar ml -i example/example_output/binary_mutation_table.tsv -p example/example_output/phenotype_table.tsv -o example_output/ -a amikacin
`````

### Regression (MIC values)

With `--task regression` the phenotype column is treated as a continuous value, e.g. a MIC, and regression models are trained (all `--ml_algorithm` choices are supported: `rf`, `xgb`, `gb`, `histgb`, `svm` (SVR) and `lr` (elastic net)).

- Phenotype values can be plain numbers (`0.5`, `4`) or censored MICs (`<=0.25`, `>32`, `≤1`), censored values are replaced by their bound. For combination drugs (`8/4`) the first component is used. Empty, `NA`, `nan` and `-` cells are skipped. Note: unlike classification, `2` is a valid value here and is not treated as missing.
- `--mic_transform`: `log2` (default) trains on log2(MIC), so one unit is one two-fold dilution. Use `none` for phenotypes that can be zero or negative.
- `--scoring`: metric used for parameter selection, `R2` (default), `RMSE`, `MAE` or `EA` (essential agreement, fraction of predictions within ±1 dilution of the true MIC, needs `log2`).
- `--sail_stratify` bins the values into quantiles so DataSAIL can stratify continuous phenotypes.
- Outputs: `*_REGRESSION_Result` (R2, RMSE, MAE, Pearson/Spearman, essential and exact agreement), `*_REGRESSION_test_predictions.tsv` (true and predicted values on log2 and MIC scale), `*_best_params.txt`, the model (`--save_model`, with a `*_model_info.txt` that records the transform; predictions of the `prediction` command are on the transformed scale, i.e. log2(MIC)) and the feature importance files.

`````shell
alpar ml -i binary_mutation_table.tsv -p mic_table.tsv -o output/ -a ciprofloxacin --task regression --ml_algorithm rf --feature_importance_analysis
`````

## Protein Report

Creates a self-contained, interactive HTML report (works offline) from a feature importance file: every protein with important mutations gets a track that shows where the mutations are (stick height = importance, colour = effect: missense, synonymous, stop, frameshift, ...), the protein sequence with mutated residues highlighted (if a GenBank reference is given) and a searchable, sortable table of all important features, including gene presence/absence features.

The report is created automatically by `alpar ml --feature_importance_analysis` next to the FIA file (`*_FIA_*_protein_report.html`), unless `--no_protein_report` is used. Give `--reference_genbank` to include protein sequences. It can also be created for existing results:

- Input, `-i`: feature importance file of the ml step (`*_FIA_gini`, `*_FIA_permutation_importance`, ...)
- Annotation, `--annotation`: `mutations_annotations.tsv` from the create_binary_tables output. Files created by this version also contain amino acid positions and protein lengths; with older files the protein length is estimated from the mutations.
- Optional: `-o` output HTML path, `--reference_genbank`, `-a` antibiotic name, `--title`

`````shell
alpar protein_report -i output/ml/seed_42_testsize_0.1_resampling_holdout_RF_FIA_gini --annotation output/mutations_annotations.tsv --reference_genbank reference.gbk -a amikacin
`````

## Citation

If you use ALPAR, please cite:

Yurtseven A, Joeres R, Kalinina OV. ALPAR: automated learning pipeline for antimicrobial resistance. Bioinformatics 2026; 42(8):btag545. doi:10.1093/bioinformatics/btag545  
Article: https://doi.org/10.1093/bioinformatics/btag545

### Plain text
Yurtseven A, Joeres R, Kalinina OV. ALPAR: automated learning pipeline for antimicrobial resistance. Bioinformatics 2026; 42(8):btag545. doi:10.1093/bioinformatics/btag545

### BibTeX
```bibtex
@article{ALPAR_2026,
  title   = {ALPAR: automated learning pipeline for antimicrobial resistance},
  author  = {Yurtseven, Alper and Joeres, Roman and Kalinina, Olga V.},
  year    = {2026},
  journal = {Bioinformatics},
  volume  = {42},
  number  = {8},
  pages   = {btag545},
  doi     = {10.1093/bioinformatics/btag545},
  url     = {https://doi.org/10.1093/bioinformatics/btag545}
}
```
