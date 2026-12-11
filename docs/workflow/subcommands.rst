###################
ALPAR Subcommands
###################

Create Binary Tables
#######

From genomic files, creates binary mutation and phenotype tables.

- **Input**, ``-i``: Path of file that contains the path of genomic fasta files per line or path of folder that has the structure: `input_folder -> antibiotic -> [Resistant, Susceptible]`.

    .. code-block:: shell

        input_folder
        ├── antibiotic1
        │   ├── Resistant
        │   │   ├── fasta1.fna
        │   │   ├── fasta2.fna
        │   │   └── ...
        │   └── Susceptible
        │       ├── fasta3.fna
        │       ├── fasta4.fna
        │       └── ...
        ├── antibiotic2
        │   ├── Resistant
        │   │   ├── fasta2.fna
        │   │   ├── fasta5.fna
        │   │   └── ...
        │   └── Susceptible
        │       ├── fasta2.fna
        │       ├── fasta3.fna
        │       └── ...
        └── ...

- **Output**, ``-o``: Output folder path, where the output will be stored. If the path exists, the ``--overwrite`` option can be used to overwrite the existing output.

- **Reference**, ``--reference``: Reference file path, accepted file formats are: ``.gbk``, ``.gbff``.

- **Custom database (Optional)[Highly recommended]**, ``--custom_database``: Fasta file path for protein database creation for Prokka. These protein fasta can be downloaded from `UniProt <https://www.uniprot.org/>`_. Accepted file format is: ``.fasta``.

- **Creation of phenotype table (Optional)**:
    - ``--create_phenotype_from_folder`` should be used.
    - ``Genomes_folder_path`` should have a structure: `input_folder -> antibiotic -> [Resistant, Susceptible] -> genomic fasta files`.

    .. code-block:: shell

        input_folder
        ├── antibiotic1
        │   ├── Resistant
        │   │   ├── fasta1.fna
        │   │   ├── fasta2.fna
        │   │   └── ...
        │   └── Susceptible
        │       ├── fasta3.fna
        │       ├── fasta4.fna
        │       └── ...
        ├── antibiotic2
        │   ├── Resistant
        │   │   ├── fasta2.fna
        │   │   ├── fasta5.fna
        │   │   └── ...
        │   └── Susceptible
        │       ├── fasta2.fna
        │       ├── fasta3.fna
        │       └── ...
        └── ...

- **Threads (Optional)**, ``--threads``: Number of threads to be used. Default value: 1

- **Memory (Optional)**, ``--ram``: Memory to be used. Default value: 4

- **Keep temporary files (Optional)**, ``--keep_temp_files``: Keep temporary files. Default value: False

**Basic usage**:

.. code-block:: shell

    alpar create_binary_tables -i example/example_files/ -o example/example_output/ --reference example/reference.gbff

Binary Table Threshold
#######

Applies a threshold to the binary mutation table and drops columns that have less than the threshold percentage. This option is useful to reduce sequencing errors in the data.

- **Input**, ``-i``: Binary mutation table path.

- **Output**, ``-o``: Output folder path, where the output will be stored. If the path exists, the ``--overwrite`` option can be used to overwrite the existing output.

- **Threshold percentage (Optional)**, ``--threshold_percentage``: Threshold percentage value to be used to drop columns. If the column sum is less than this value, columns will be deleted from the table. Default value: 0.2

- **Keep temporary files (Optional)**, ``--keep_temp_files``: Keep temporary files. Default value: False

**Basic usage**:

.. code-block:: shell

    alpar binary_tables_threshold -i example/example_output/binary_mutation_table.tsv -o example/example_output/

Phylogenetic Tree
#######

Runs the phylogeny pipeline to create a phylogenetic tree (alignment-free) with MashTree.

- **Input**, ``-i``: Text file that contains the path of each strain per line. It can be found in the ``create_binary_tables`` output path as ``strains.txt``.

- **Output**, ``-o``: Output folder path, where the output will be stored. If the path exists, the ``--overwrite`` option can be used to overwrite the existing output.

- **Random names dictionary path (Optional)**, ``--random_names_dict``: Random names text file path. If not provided, the strain's original names will be used for the phylogenetic tree.

- **Keep temporary files (Optional)**, ``--keep_temp_files``: Keep temporary files. Default value: False

**Basic usage**:

.. code-block:: shell

    alpar phylogenetic_tree -i example/example_output/strains.txt -o example/example_output/ --random_names_dict example/example_output/random_names.txt

PanACoTA
#######

Runs the PanACoTA pipeline to create a phylogenetic tree (alignment-based). Requires more time and resources than the ``phylogenetic_tree`` command.

- **Input**, ``-i``: Text file that contains the path of each strain per line. It can be found in the ``create_binary_tables`` output path as ``strains.txt``.

- **Output**, ``-o``: Output folder path, where the output will be stored. If the path exists, the ``--overwrite`` option can be used to overwrite the existing output.

- **Random names dictionary path (Optional)**, ``--random_names_dict``: Random names text file path. If not provided, the strain's original names will be used for the phylogenetic tree.

- **Keep temporary files (Optional)**, ``--keep_temp_files``: Keep temporary files. Default value: False

**Basic usage**:

.. code-block:: shell

    alpar panacota -i example/example_output/strains.txt -o example/example_output/

GWAS
#######

Runs GWAS analysis to detect important mutations in the data.

- **Input**, ``-i``: Binary mutation table path that is created via the ``create_binary_tables`` command. It can be found in the ``create_binary_tables`` output path as ``binary_mutation_table_with_gene_presence_absence.tsv`` or ``binary_mutation_table.tsv``. If a threshold is applied, it can be found in the ``binary_table_threshold`` output path as ``binary_mutation_table_threshold_*_percent.tsv``.

- **Phenotype**, ``-p``: Binary phenotype table path. It can be found in the ``create_binary_tables`` output path as ``phenotype_table.tsv`` if ``--create_phenotype_from_folder`` is used. It can also be created manually and used.

- **Tree**, ``-t``: Phylogenetic tree path. It can be found in the ``panacota`` output path as ``phylogenetic_tree.newick`` or the ``phylogeny`` output path as ``phylogenetic_tree.tree``.

- **Output**, ``-o``: Output folder path, where the output will be stored. If the path exists, the ``--overwrite`` option can be used to overwrite the existing output.

**Basic usage**:

.. code-block:: shell

    alpar gwas -i example/example_output/binary_mutation_table_with_gene_presence_absence.tsv -p example/example_output/phenotype_table.tsv -t example/example_output/phylogeny/phylogenetic_tree.tree -o example_output/

Phylogeny Related Parallelism Score
#######

Runs PRPS (Phylogeny-Related Parallelism Score) to detect mutations that are more likely associated with phylogeny rather than antimicrobial resistance. Introduced in `Yurtseven et al. 2023 <https://doi.org/10.1186/s12866-023-03147-7>`_.

- **Input**, ``-i``: Binary mutation table path that is created via the ``create_binary_tables`` command. It can be found in the ``create_binary_tables`` output path as ``binary_mutation_table_with_gene_presence_absence.tsv`` or ``binary_mutation_table.tsv``. If a threshold is applied, it can be found in the ``binary_table_threshold`` output path as ``binary_mutation_table_threshold_*_percent.tsv`.

- **Tree**, ``--tree``: Phylogenetic tree path. It can be found in the ``panacota`` output path as ``phylogenetic_tree.newick`` or the ``phylogeny`` output path as ``phylogenetic_tree.tree``.

- **Output**, ``-o``: Output folder path, where the output will be stored. If the path exists, the ``--overwrite`` option can be used to overwrite the existing output.

- **Threads (Optional)**, ``--threads``: Number of threads to be used. Default value: 1

- **Keep temporary files (Optional)**, ``--keep_temp_files``: Keep temporary files. Default value: False

- **Temporary directory (Optional)**, ``--temp``: Directory where temporary files will be stored. Default value: ``temp`` forlder in output directory.

**Basic usage**:

.. code-block:: shell

    alpar prps -i example/example_output/binary_mutation_table.tsv -t example/example_output/phylogeny/phylogenetic_tree.tree -o example_output/

Machine Learning
#######

Trains machine learning models with classification algorithms on the data and optimizes them.

Available classification algorithms: Random Forest, Support Vector Machine, and Gradient Boosting.

- **Input**, ``-i``: Binary mutation table path that is created via the ``create_binary_tables`` command. It can be found in the ``create_binary_tables`` output path as ``binary_mutation_table_with_gene_presence_absence.tsv`` or ``binary_mutation_table.tsv``.

- **Phenotype**, ``-p``: Binary phenotype table path. It can be found in the ``create_binary_tables`` output path as ``phenotype_table.tsv`` if ``--create_phenotype_from_folder`` is used. It can also be created manually and used.

- **Output**, ``-o``: Output folder path, where the output will be stored. If the path exists, the ``--overwrite`` option can be used to overwrite the existing output.

- **Antibiotic**, ``-a``: Antibiotic name that the model will be trained on. This should match the name of the column that represents the phenotype in the binary phenotype table. If none is provided, all the columns will be used.

- **Optional arguments**:
    - **Machine learning algorithm**, ``--ml_algorithm``: Classification algorithm to be used. Available options: ``[rf, svm, gb, histgb, xgb]``.
    - **Resampling strategy**, ``--resampling_strategy``: Resampling strategy to be used. Available options: ``[holdout, cv]``.
    - **Parameter optimization**, ``--parameter_optimization``: Parameter optimization for the model with `autosklearn <https://automl.github.io/auto-sklearn/master/index.html>`_.
    - **Save model**, ``--save_model``: Save the trained model.
    - **Feature importance analysis**, ``--feature_importance_analysis``: Analyze important features in the model with Gini importance (for RF, GB & XGB) or permutation importance (for SVM, RF, GB & XGB).
    - **Datasail**, ``--sail``: Splits data into training, validation and test sets against information leakage to train better models. Parameters are selected on the validation set (``--validation_split``, default 0.10) and the test set (``--test_train_split``, default 0.10) is only used for the final evaluation. If DataSAIL cannot split the data, it is retried with more relaxed epsilon/delta values (and without stratification if ``--sail_stratify`` was used); if that also fails, a random split is used and a warning is printed (attempts are logged in ``datasail/datasail_attempts.log``). Requires a text file that contains the path of each strain per line. It can be found in the ``create_binary_tables`` output path as ``strains.txt``.

    - **Task**, ``--task``: ``classification`` (default) for binary 0/1 phenotypes or ``regression`` for continuous phenotypes such as MIC values (see below).
    - **Protein report**, ``--reference_genbank`` / ``--no_protein_report``: after feature importance analysis an interactive HTML protein report is created (see `Protein Report`_).

    More optional arguments can be found in the help page:

    .. code-block:: shell

        alpar ml -h

**Regression (MIC values)**:

With ``--task regression`` the phenotype column is treated as a continuous value (e.g. MIC) and regression models are trained. All ``--ml_algorithm`` choices are supported: ``rf``, ``xgb``, ``gb``, ``histgb``, ``svm`` (SVR) and ``lr`` (elastic net).

- Phenotype values can be plain numbers (``0.5``, ``4``) or censored MICs (``<=0.25``, ``>32``); censored values are replaced by their bound. For combination drugs (``8/4``) the first component is used. Empty, ``NA``, ``nan`` and ``-`` cells are skipped; unlike classification, ``2`` is a valid value.
- ``--mic_transform``: ``log2`` (default, one unit = one two-fold dilution) or ``none``.
- ``--scoring``: ``R2`` (default), ``RMSE``, ``MAE`` or ``EA`` (essential agreement: prediction within ±1 dilution, needs ``log2``).
- ``--sail_stratify`` bins the values into quantiles so DataSAIL can stratify continuous phenotypes.
- Outputs: ``*_REGRESSION_Result`` (R2, RMSE, MAE, Pearson/Spearman, essential and exact agreement), ``*_REGRESSION_test_predictions.tsv``, ``*_best_params.txt``, the model (``--save_model``) and feature importance files. Predictions of the ``prediction`` command are on the transformed scale (log2(MIC)).

.. code-block:: shell

    alpar ml -i binary_mutation_table.tsv -p mic_table.tsv -o output/ -a ciprofloxacin --task regression --ml_algorithm rf --feature_importance_analysis

**Basic usage**:

.. code-block:: shell

    alpar ml -i example/example_output/binary_mutation_table.tsv -p example/example_output/phenotype_table.tsv -o example_output/ -a amikacin

Protein Report
#######

Creates a self-contained, interactive HTML report from a feature importance file: one track per protein with the important mutations (stick height = importance, colour = effect class), the protein sequence with mutated residues highlighted (with ``--reference_genbank``) and a searchable, sortable table of all important features. It is created automatically by ``alpar ml --feature_importance_analysis`` (disable with ``--no_protein_report``) and can be created for existing results:

- **Input**, ``-i``: Feature importance file of the ml step (``*_FIA_gini``, ``*_FIA_permutation_importance``, ...).
- **Annotation**, ``--annotation``: ``mutations_annotations.tsv`` from the ``create_binary_tables`` output.
- **Optional arguments**: ``-o`` output HTML path, ``--reference_genbank``, ``-a`` antibiotic name, ``--title``.

**Basic usage**:

.. code-block:: shell

    alpar protein_report -i output/ml/seed_42_testsize_0.1_resampling_holdout_RF_FIA_gini --annotation output/mutations_annotations.tsv --reference_genbank reference.gbk
