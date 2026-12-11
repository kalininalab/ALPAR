"""
Regression support for continuous phenotypes, e.g. MIC (minimum inhibitory concentration) values.

MIC values are usually reported on a two-fold dilution scale and can be censored
("<=0.25", ">32"). They are parsed by `parse_mic_value` and, by default, log2 transformed
so that one unit corresponds to one dilution step. Models are trained on the transformed
scale and all metrics are reported on that scale; when the log2 transform is used, the
essential agreement (prediction within +/- 1 dilution of the true MIC) is reported as well.
"""

import csv
import math
import os
import pickle
import re
import sys

import numpy as np

import warnings

warnings.filterwarnings("ignore")

csv.field_size_limit(sys.maxsize)

ACCEPTED_REGRESSION_SCORING = ["R2", "RMSE", "MAE", "EA"]
ACCEPTED_MIC_TRANSFORMS = ["log2", "none"]

_MISSING_VALUES = {"", "na", "nan", "n/a", "none", "null", "-", "?"}
_MIC_PATTERN = re.compile(r"^(<=|>=|=<|=>|<|>|≤|≥|=)?\s*([0-9]*\.?[0-9]+(?:[eE][-+]?[0-9]+)?)")


def parse_mic_value(value):
    """
    Parses a phenotype cell into a float. Returns None for missing / unparsable values.

    Accepted forms: "4", "0.25", "<=0.25", ">32", "≤1", "=8", "2/38" (combination drugs,
    the first component is used), "8 mg/L". Censored values are replaced by their bound.
    """
    if value is None:
        return None
    text = str(value).strip().replace(",", ".")
    if text.lower() in _MISSING_VALUES:
        return None
    match = _MIC_PATTERN.match(text)
    if not match:
        return None
    number = float(match.group(2))
    if math.isnan(number) or math.isinf(number):
        return None
    return number


def transform_phenotype(values, mic_transform):
    values = np.asarray(values, dtype=float)
    if mic_transform == "log2":
        if np.any(values <= 0):
            raise ValueError("log2 transform needs strictly positive MIC values. Use --mic_transform none for phenotypes that can be zero or negative.")
        return np.log2(values)
    return values


def inverse_transform_phenotype(values, mic_transform):
    values = np.asarray(values, dtype=float)
    if mic_transform == "log2":
        return np.power(2.0, values)
    return values


def regression_metrics(y_true, y_pred, mic_transform="log2"):
    """Returns an ordered dict of regression metrics (on the transformed scale)."""
    from sklearn.metrics import r2_score, mean_squared_error, mean_absolute_error, median_absolute_error, explained_variance_score
    from scipy.stats import pearsonr, spearmanr

    y_true = np.asarray(y_true, dtype=float)
    y_pred = np.asarray(y_pred, dtype=float)

    metrics = {}
    metrics["R2"] = r2_score(y_true, y_pred) if len(y_true) > 1 else float("nan")
    metrics["RMSE"] = float(np.sqrt(mean_squared_error(y_true, y_pred)))
    metrics["MAE"] = float(mean_absolute_error(y_true, y_pred))
    metrics["Median absolute error"] = float(median_absolute_error(y_true, y_pred))
    metrics["Explained variance"] = explained_variance_score(y_true, y_pred) if len(y_true) > 1 else float("nan")

    if len(y_true) > 1 and np.std(y_true) > 0 and np.std(y_pred) > 0:
        metrics["Pearson r"] = float(pearsonr(y_true, y_pred)[0])
        metrics["Spearman rho"] = float(spearmanr(y_true, y_pred)[0])
    else:
        metrics["Pearson r"] = float("nan")
        metrics["Spearman rho"] = float("nan")

    if mic_transform == "log2":
        # One log2 unit == one two-fold dilution step
        diff = np.abs(y_true - y_pred)
        metrics["Essential agreement (+/-1 dilution)"] = float(np.mean(diff <= 1.0 + 1e-9))
        metrics["Exact agreement (rounded to dilution)"] = float(np.mean(np.round(y_pred) == np.round(y_true)))
        metrics["Within +/-2 dilutions"] = float(np.mean(diff <= 2.0 + 1e-9))

    return metrics


def _scoring_function(scoring, mic_transform):
    """Returns a 'higher is better' scoring function and a sklearn scorer string / callable."""
    from sklearn.metrics import r2_score, mean_squared_error, mean_absolute_error, make_scorer

    if scoring == "R2":
        return r2_score, "r2"
    if scoring == "RMSE":
        return (lambda y, p: -float(np.sqrt(mean_squared_error(y, p)))), "neg_root_mean_squared_error"
    if scoring == "MAE":
        return (lambda y, p: -float(mean_absolute_error(y, p))), "neg_mean_absolute_error"
    if scoring == "EA":
        if mic_transform != "log2":
            raise ValueError("EA (essential agreement) scoring needs --mic_transform log2.")

        def ea(y, p):
            return float(np.mean(np.abs(np.asarray(y) - np.asarray(p)) <= 1.0 + 1e-9))
        return ea, make_scorer(ea)
    raise ValueError(f"Unknown regression scoring method: {scoring}")


def _param_grid(model_type, param_grid_size, random_seed, n_jobs, device):
    """Returns (estimator, param_grid) for the given regression model."""
    from sklearn.ensemble import RandomForestRegressor, GradientBoostingRegressor, HistGradientBoostingRegressor
    from sklearn.linear_model import ElasticNet
    from sklearn.svm import SVR

    if model_type == "rf":
        estimator = RandomForestRegressor(random_state=random_seed, n_jobs=n_jobs)
        grids = {
            "small": {"max_depth": [3, 6, 9], "min_samples_leaf": [1], "min_samples_split": [2], "n_estimators": [500, 1000], "max_features": [0.5]},
            "medium": {"max_depth": [3, 5, 7, 9], "min_samples_leaf": [1, 5, 10], "min_samples_split": [2, 4, 6], "n_estimators": [50, 100, 200], "max_features": [0.5, 0.7]},
            "large": {"max_depth": [3, 5, 7, 9, 11, 13, 15, 17], "min_samples_leaf": [1, 3, 5, 7, 9, 11], "min_samples_split": [2, 4, 6, 8, 10], "n_estimators": [10, 50, 100, 200, 500], "max_features": [0.3, 0.5, 0.7]},
        }
    elif model_type == "xgb":
        import xgboost as xgb
        estimator = xgb.XGBRegressor(objective="reg:squarederror", random_state=random_seed, n_jobs=n_jobs, device=device)
        grids = {
            "small": {"max_depth": [3, 6, 9], "min_child_weight": [1, 5], "subsample": [0.8], "colsample_bytree": [0.8], "learning_rate": [0.01, 0.05, 0.1], "n_estimators": [500, 1000]},
            "medium": {"max_depth": [3, 5, 7, 9], "min_child_weight": [1, 3, 5], "subsample": [0.6, 0.8, 1.0], "colsample_bytree": [0.6, 0.8, 1.0], "learning_rate": [0.01, 0.1, 0.2], "n_estimators": [50, 100, 200]},
            "large": {"max_depth": [3, 5, 7, 9, 11, 13, 15, 17], "min_child_weight": [1, 3, 5, 7, 9], "subsample": [0.4, 0.6, 0.8, 1.0], "colsample_bytree": [0.4, 0.6, 0.8, 1.0], "learning_rate": [0.01, 0.05, 0.1, 0.2], "n_estimators": [10, 50, 100, 200, 500]},
        }
    elif model_type == "lr":
        # Regularized linear regression (elastic net covers lasso (l1_ratio=1) and ridge-like (small l1_ratio) models)
        estimator = ElasticNet(random_state=random_seed, max_iter=5000)
        grids = {
            "small": {"alpha": [0.001, 0.01, 0.1, 1.0], "l1_ratio": [0.1, 0.5, 1.0]},
            "medium": {"alpha": [0.0001, 0.001, 0.01, 0.1, 1.0, 10.0], "l1_ratio": [0.1, 0.3, 0.5, 0.7, 0.9, 1.0]},
            "large": {"alpha": np.logspace(-5, 2, 15).tolist(), "l1_ratio": [0.05, 0.1, 0.3, 0.5, 0.7, 0.9, 0.95, 1.0]},
        }
    elif model_type == "svm":
        estimator = SVR(kernel="linear")
        grids = {
            "small": {"C": [0.1, 1.0, 10.0], "epsilon": [0.1, 0.5]},
            "medium": {"C": [0.01, 0.1, 1.0, 10.0], "epsilon": [0.05, 0.1, 0.5, 1.0], "kernel": ["linear", "rbf"]},
            "large": {"C": np.logspace(-3, 3, 7).tolist(), "epsilon": [0.05, 0.1, 0.25, 0.5, 1.0], "kernel": ["linear", "rbf"]},
        }
    elif model_type == "gb":
        estimator = GradientBoostingRegressor(random_state=random_seed)
        grids = {
            "small": {"n_estimators": [100, 300], "max_depth": [2, 3, 5], "learning_rate": [0.05, 0.1]},
            "medium": {"n_estimators": [50, 100, 200, 400], "max_depth": [2, 3, 5, 7], "learning_rate": [0.01, 0.05, 0.1], "subsample": [0.8, 1.0]},
            "large": {"n_estimators": [50, 100, 200, 400, 800], "max_depth": [2, 3, 5, 7, 9], "learning_rate": [0.01, 0.05, 0.1, 0.2], "subsample": [0.6, 0.8, 1.0]},
        }
    elif model_type == "histgb":
        estimator = HistGradientBoostingRegressor(random_state=random_seed)
        grids = {
            "small": {"max_leaf_nodes": [15, 31], "max_iter": [100, 300], "learning_rate": [0.05, 0.1]},
            "medium": {"max_leaf_nodes": [15, 31, 63], "max_iter": [100, 200, 400], "learning_rate": [0.01, 0.05, 0.1], "max_features": [0.5, 1.0]},
            "large": {"max_leaf_nodes": [15, 31, 41, 51, 63, 101], "max_iter": [100, 200, 300, 400, 500], "learning_rate": [0.01, 0.05, 0.1, 0.2], "max_features": [0.1, 0.5, 1.0]},
        }
    else:
        raise ValueError(f"Unknown model type for regression: {model_type}")

    return estimator, grids.get(param_grid_size, grids["large"])


def _stratification_bins(y, n_bins=5):
    """Quantile bins of a continuous target, usable for stratified splitting. Returns None if not possible."""
    y = np.asarray(y, dtype=float)
    if len(y) < 2 * n_bins:
        return None
    edges = np.unique(np.quantile(y, np.linspace(0, 1, n_bins + 1)[1:-1]))
    bins = np.digitize(y, edges)
    _, counts = np.unique(bins, return_counts=True)
    if len(counts) < 2 or counts.min() < 2:
        return None
    return bins


def _split(X, y, test_size, random_seed, stratify):
    import sklearn.model_selection
    strat = _stratification_bins(y) if stratify else None
    try:
        return sklearn.model_selection.train_test_split(X, y, random_state=random_seed, test_size=test_size, stratify=strat)
    except ValueError:
        return sklearn.model_selection.train_test_split(X, y, random_state=random_seed, test_size=test_size)


def load_regression_data(binary_mutation_table, phenotype_table, antibiotic):
    """
    Reads the genotype table and the continuous phenotype column of the given antibiotic.
    Strains with missing / unparsable phenotypes are skipped.
    Returns (strains, genotype_array, raw_phenotype_values, feature_names).
    """
    with open(phenotype_table, "r") as file:
        reader = csv.reader(file, delimiter="\t")
        pheno_headers = next(reader)
        phenotype_data = {rows[0]: rows[1:] for rows in reader if rows}

    if antibiotic not in pheno_headers:
        raise ValueError(f"Antibiotic '{antibiotic}' is not a column of the phenotype table {phenotype_table}.")
    antibiotic_index = pheno_headers.index(antibiotic) - 1

    usable = {}
    skipped_missing = 0
    for strain, pheno_row in phenotype_data.items():
        value = parse_mic_value(pheno_row[antibiotic_index]) if len(pheno_row) > antibiotic_index else None
        if value is None:
            skipped_missing += 1
        else:
            usable[strain] = value

    # Genotype tables can be very large: rows are streamed and only strains with a usable phenotype are kept,
    # stored as int8
    strains, genotypes, phenotypes = [], [], []
    with open(binary_mutation_table, "r") as file:
        header_line = file.readline().rstrip("\n").split("\t")
        feature_names = header_line[1:]
        for line in file:
            strain, _, rest = line.rstrip("\n").partition("\t")
            if strain not in usable:
                continue
            row = np.array(rest.split("\t"), dtype=np.float32).astype(np.int8)
            if len(row) != len(feature_names):
                raise ValueError(f"Row of {strain} has {len(row)} values, header has {len(feature_names)} features.")
            strains.append(strain)
            genotypes.append(row)
            phenotypes.append(usable[strain])

    if skipped_missing:
        print(f"Skipped {skipped_missing} strains with missing or unparsable {antibiotic} phenotype values.")
    missing_genotype = len(usable) - len(strains)
    if missing_genotype:
        print(f"Skipped {missing_genotype} strains with a phenotype but no row in the genotype table.")
    if len(strains) == 0:
        raise ValueError(f"No strain has a usable continuous phenotype for {antibiotic}.")

    return strains, np.vstack(genotypes), np.array(phenotypes, dtype=float), feature_names


def _write_feature_importances(path, feature_names, importances, important_feature_limit):
    order = np.argsort(importances)[::-1]
    pairs = [(feature_names[i], float(importances[i])) for i in order]
    with open(path, "w") as ofile:
        if important_feature_limit == -1:
            pairs = [p for p in pairs if p[1] > 0]
        else:
            pairs = pairs[:min(important_feature_limit, len(pairs))]
        for name, value in pairs:
            ofile.write(f"{name}\t{value}\n")


def regression_ml(binary_mutation_table, phenotype_table, antibiotic, random_seed, cv_split, test_size, output_folder, n_jobs, temp_folder, ram, model_type, feature_importance_analysis=False, save_model=False, resampling_strategy="holdout", custom_scorer="R2", fia_repeats=5, train=[], test=[], validation=[], validation_size=0.1, stratify=True, feature_importance_analysis_strategy="gini", important_feature_limit=10, param_grid_size="small", parameter_search_strategy="grid_search", parameter_search_n_iter=20, device="cpu", mic_transform="log2"):
    """
    Trains a regression model for a continuous phenotype (e.g. MIC). Mirrors `combined_ml`:
    parameters are selected on the validation set (or with CV on the train set when
    resampling_strategy == "cv") and the final model is evaluated once on the test set.

    Outputs (prefix seed_<seed>_testsize_<size>_resampling_<strategy>_<MODEL>_REGRESSION):
      _Result                 metrics on the test set
      _best_params.txt        selected parameters, validation & test score
      _test_predictions.tsv   strain, true and predicted values (transformed and original scale)
      _model.sav              pickled model (with --save_model)
      _FIA_<strategy>         feature importances (with feature importance analysis)

    Returns the feature importance file path, or None.
    """
    from sklearn.base import clone
    from sklearn.model_selection import GridSearchCV, ParameterGrid
    from sklearn.inspection import permutation_importance

    if mic_transform not in ACCEPTED_MIC_TRANSFORMS:
        raise ValueError(f"mic_transform should be one of {ACCEPTED_MIC_TRANSFORMS}")

    output_file_template = f"seed_{random_seed}_testsize_{test_size}_resampling_{resampling_strategy}_{model_type.upper()}_REGRESSION"

    strains, genotype_array, raw_phenotypes, feature_names = load_regression_data(binary_mutation_table, phenotype_table, antibiotic)
    phenotype_array = transform_phenotype(raw_phenotypes, mic_transform)
    strain_array = np.array(strains)
    strain_to_index = {strain: idx for idx, strain in enumerate(strains)}

    print(f"Regression target: {antibiotic}, transform: {mic_transform}, number of strains: {len(strains)}")
    print(f"Target (transformed) mean: {phenotype_array.mean():.3f}, std: {phenotype_array.std():.3f}, min: {phenotype_array.min():.3f}, max: {phenotype_array.max():.3f}")

    indices = np.arange(len(strains))

    def _collect(strain_list):
        return np.array([strain_to_index[s] for s in strain_list if s in strain_to_index], dtype=int)

    if len(train) == 0 and len(test) == 0:
        test_size_f, validation_size_f = float(test_size), float(validation_size)
        if test_size_f + validation_size_f >= 1:
            raise ValueError("test_train_split + validation_split must be smaller than 1.")
        idx_trainval, idx_test, _, _ = _split(indices, phenotype_array, test_size_f, random_seed, stratify)
        idx_train, idx_validation, _, _ = _split(idx_trainval, phenotype_array[idx_trainval], validation_size_f / (1 - test_size_f), random_seed, stratify)
    else:
        idx_train, idx_validation, idx_test = _collect(train), _collect(validation), _collect(test)
        if len(idx_validation) == 0:
            print("Warning: No validation strains were found. A validation set is randomly carved out of the train set, "
                  "which does not account for relatedness between strains. Provide a validation split (--sail or "
                  "--validation_strains_file) to avoid information leakage.")
            idx_train, idx_validation, _, _ = _split(idx_train, phenotype_array[idx_train], float(validation_size), random_seed, stratify)

    X_train, y_train = genotype_array[idx_train], phenotype_array[idx_train]
    X_validation, y_validation = genotype_array[idx_validation], phenotype_array[idx_validation]
    X_test, y_test = genotype_array[idx_test], phenotype_array[idx_test]

    print(f"Train set size: {len(y_train)}, validation set size: {len(y_validation)}, test set size: {len(y_test)}")
    if len(y_test) == 0 or len(y_train) == 0:
        raise ValueError("Train or test set is empty, check the provided strain lists.")

    scoring_function, sklearn_scorer = _scoring_function(custom_scorer, mic_transform)
    estimator, param_grid = _param_grid(model_type, param_grid_size, random_seed, n_jobs, device)

    if resampling_strategy == "cv":
        print(f"Running {cv_split}-fold grid search on the train set...")
        search = GridSearchCV(estimator, param_grid, cv=cv_split, scoring=sklearn_scorer, n_jobs=n_jobs, verbose=1)
        search.fit(X_train, y_train)
        model, best_params, best_score = search.best_estimator_, search.best_params_, search.best_score_
    else:
        if parameter_search_strategy == "random_search":
            from sr_amr.ml import parameter_sampler
            candidates = parameter_sampler(param_grid, n_iter=parameter_search_n_iter)
        else:
            candidates = list(ParameterGrid(param_grid))

        model, best_params, best_score = None, None, -float("inf")
        for i, params in enumerate(candidates, 1):
            print(f"Training model {i} / {len(candidates)} with parameters: {params}")
            candidate = clone(estimator).set_params(**params)
            candidate.fit(X_train, y_train)
            score = scoring_function(y_validation, candidate.predict(X_validation))
            if score > best_score:
                model, best_params, best_score = candidate, params, score

    y_hat = model.predict(X_test)
    test_score = scoring_function(y_test, y_hat)

    # Scores of RMSE/MAE are stored negated during the search, report them as positive values
    sign = -1 if custom_scorer in ("RMSE", "MAE") else 1

    with open(os.path.join(output_folder, f"{output_file_template}_best_params.txt"), "w") as param_file:
        param_file.write(f"Best {custom_scorer} validation result for {antibiotic}: {sign * best_score}\n")
        param_file.write(f"Parameters: {best_params}\n")
        param_file.write(f"Test {custom_scorer} result for {antibiotic}: {sign * test_score}\n")

    metrics = regression_metrics(y_test, y_hat, mic_transform)
    with open(os.path.join(output_folder, f"{output_file_template}_Result"), "w") as ofile:
        ofile.write("Task: regression\n")
        ofile.write(f"Phenotype transform: {mic_transform}\n")
        ofile.write(f"Number of test strains: {len(y_test)}\n")
        for name, value in metrics.items():
            ofile.write(f"{name}: {value}\n")

    with open(os.path.join(output_folder, f"{output_file_template}_test_predictions.tsv"), "w") as ofile:
        if mic_transform == "log2":
            ofile.write("Strain\tTrue_log2\tPredicted_log2\tTrue_MIC\tPredicted_MIC\n")
            for strain, t, p in zip(strain_array[idx_test], y_test, y_hat):
                ofile.write(f"{strain}\t{t:.4f}\t{p:.4f}\t{2.0 ** t:.6g}\t{2.0 ** p:.6g}\n")
        else:
            ofile.write("Strain\tTrue\tPredicted\n")
            for strain, t, p in zip(strain_array[idx_test], y_test, y_hat):
                ofile.write(f"{strain}\t{t:.6g}\t{p:.6g}\n")

    if save_model:
        with open(os.path.join(output_folder, f"{output_file_template}_model.sav"), "wb") as model_file:
            pickle.dump(model, model_file)
        with open(os.path.join(output_folder, f"{output_file_template}_model_info.txt"), "w") as info_file:
            info_file.write("task\tregression\n")
            info_file.write(f"mic_transform\t{mic_transform}\n")
            info_file.write(f"antibiotic\t{antibiotic}\n")

    if not feature_importance_analysis:
        return None

    print("Performing feature importance analysis...")
    fia_path = os.path.join(output_folder, f"{output_file_template}_FIA_{feature_importance_analysis_strategy}")

    if feature_importance_analysis_strategy == "gini":
        if model_type in ("rf", "gb", "xgb"):
            importances = np.asarray(model.feature_importances_, dtype=float)
        elif model_type == "lr" or (model_type == "svm" and getattr(model, "kernel", None) == "linear"):
            print(f"Warning! {model_type.upper()} has no impurity based importances. Using absolute feature weights instead.")
            importances = np.abs(np.ravel(model.coef_))
        else:
            print(f"Warning! {model_type.upper()} cannot be used with 'gini' feature importance analysis strategy. Running permutation importance instead.")
            r = permutation_importance(model, X_test, y_test, n_repeats=fia_repeats, random_state=random_seed, n_jobs=n_jobs, scoring=sklearn_scorer)
            importances = r.importances_mean
        _write_feature_importances(fia_path, feature_names, importances, important_feature_limit)

    elif feature_importance_analysis_strategy == "permutation_importance":
        r = permutation_importance(model, X_test, y_test, n_repeats=fia_repeats, random_state=random_seed, n_jobs=n_jobs, scoring=sklearn_scorer)
        with open(fia_path, "w") as ofile:
            for i in r.importances_mean.argsort()[::-1]:
                if r.importances_mean[i] - 2 * r.importances_std[i] > 0:
                    ofile.write(f"{feature_names[i]:<8};{r.importances_mean[i]:.3f};+/-{r.importances_std[i]:.3f}\n")
    else:
        print("Error: Invalid feature importance analysis strategy.")
        return None

    return fia_path


def stratification_labels_for_datasail(phenotype_table, antibiotic, mic_transform="log2", n_bins=4):
    """
    DataSAIL stratifies on class labels. For a continuous phenotype the values are binned into
    quantile bins and the bin index is used as label. Returns {antibiotic: {strain: label}}.
    """
    with open(phenotype_table, "r") as file:
        reader = csv.reader(file, delimiter="\t")
        headers = next(reader)
        rows = {r[0]: r[1:] for r in reader}
    index = headers.index(antibiotic) - 1
    values = {s: parse_mic_value(r[index]) for s, r in rows.items() if len(r) > index}
    values = {s: v for s, v in values.items() if v is not None and (mic_transform != "log2" or v > 0)}
    if not values:
        return None
    strains = list(values)
    y = transform_phenotype([values[s] for s in strains], mic_transform)
    edges = np.unique(np.quantile(y, np.linspace(0, 1, n_bins + 1)[1:-1]))
    bins = np.digitize(y, edges)
    return {antibiotic: {s: int(b) for s, b in zip(strains, bins)}}
