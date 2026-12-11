import pandas as pd
from pathlib import Path
import os
import shutil

import warnings

warnings.filterwarnings("ignore")

def datasail_pre_precessor(strains_text_file, temp_folder, random_names_dict, output_folder, cpus=1, env_name=None):

    os.makedirs(os.path.join(temp_folder, "fasta_files"), exist_ok=True)

    fasta_files_folder = os.path.join(temp_folder, "fasta_files")

    random_names_will_be_used = False

    if random_names_dict != None:
        random_names_will_be_used = True
        random_names = {}
        random_names_to_strains = {}
        with open(random_names_dict, "r") as infile:
            lines = infile.readlines()
            for line in lines:
                splitted = line.split("\t")
                random_names[splitted[0].strip()] = splitted[1].strip()
                random_names_to_strains[splitted[1].strip(
                )] = splitted[0].strip()

    already_copied = []

    with open(strains_text_file, "r") as infile:
        lines = infile.readlines()
        for line in lines:
            strain_path = line.strip()
            if random_names_will_be_used:
                if not random_names[os.path.splitext(line.split('/')[-1].strip())[0]] in already_copied:
                    shutil.copy2(
                        strain_path, f"{fasta_files_folder}/{random_names[os.path.splitext(line.split('/')[-1].strip())[0]]}")
                    already_copied.append(
                        random_names[os.path.splitext(line.split('/')[-1].strip())[0]])
            else:
                if not line.split('/')[-1].strip() in already_copied:
                    shutil.copy2(
                        strain_path, f"{fasta_files_folder}/{line.split('/')[-1].strip()}")
                    already_copied.append(line.split('/')[-1].strip())

    if os.path.exists(f"{os.path.dirname(output_folder)}/snippy_processed_strains.txt"):

        snippy_dir = []

        with open(f"{os.path.dirname(output_folder)}/snippy_processed_strains.txt", "r") as snippy_processed_strains_file:
            snippy_processed_strains_file_lines = snippy_processed_strains_file.readlines()
            for line in snippy_processed_strains_file_lines:
                snippy_dir.append(line.strip())

        the_names_will_be_skipped = []

        copied_files = os.listdir(f"{fasta_files_folder}")

        for file in copied_files:
            filename_without_ext = os.path.splitext(file)[0]
            if filename_without_ext not in snippy_dir:
                the_names_will_be_skipped.append(file)

        for file in the_names_will_be_skipped:
            os.remove(f"{fasta_files_folder}/{file}")

    mash_sketch_command = f"mash sketch -p {cpus} -o {temp_folder}/mash_sketch {fasta_files_folder}/*"

    if env_name:
        mash_sketch_command = f"conda run -n {env_name} --no-capture-output {mash_sketch_command}"

    os.system(mash_sketch_command)

    mash_dist_command = f"mash dist -p {cpus} -t {temp_folder}/mash_sketch.msh {temp_folder}/mash_sketch.msh > {temp_folder}/distance_matrix.tsv"

    if env_name:
        mash_dist_command = f"conda run -n {env_name} --no-capture-output {mash_dist_command}"

    os.system(mash_dist_command)

    with open(f"{output_folder}/distance_matrix.tsv", "w") as ofile:
        with open(f"{temp_folder}/distance_matrix.tsv") as dist_matr_file:
            lines = dist_matr_file.readlines()

        first_line_splitted = lines[0].split("\t")

        first_line = ""
        for split in first_line_splitted:
            if "/" in split:
                splitted2 = split.split("/")
                first_line += f"{splitted2[-1].strip()}\t"
            else:
                first_line += f"{split.strip()}\t"

        ofile.write(f"{first_line.strip()}\n")

        for line in lines[1:]:

            print_line = ""

            splitted = line.split("\t")

            for split in splitted:
                if "/" in split:
                    splitted2 = split.split("/")
                    print_line += f"{splitted2[-1].strip()}\t"
                else:
                    print_line += f"{split.strip()}\t"

            ofile.write(f"{print_line.strip()}\n")

def _run_datasail_once(dm, distance_matrix, splits, max_time, cpus, epsilon, delta, solver, strat):
    """Runs DataSAIL once and returns the C1e assignment dict, raises if the split is unusable."""
    from datasail.sail import datasail

    kwargs = dict(techniques=["C1e"], splits=splits, names=["train", "validation", "test"], e_type="P",
                  e_data=[(n, "a" * i) for i, n in enumerate(dm.columns)], e_dist=Path(distance_matrix),
                  max_sec=max_time, threads=cpus, verbose="I", delta=delta, epsilon=epsilon, runs=1,
                  solver=solver, linkage="average")
    if strat is None:
        kwargs.update(e_clusters=50)
    else:
        kwargs.update(cache=False, e_strat=strat, e_clusters=100)

    result, _, _ = datasail(**kwargs)
    assignment = result["C1e"][0]
    present = set(assignment.values())
    missing = [n for n in ("train", "validation", "test") if n not in present]
    if missing:
        raise RuntimeError(f"DataSAIL returned empty split(s): {', '.join(missing)}")
    return assignment


def datasail_runner(distance_matrix, output_folder, splits=[0.8, 0.1, 0.1], cpus=1, max_time=600, epsilon=0.1, delta=0.1, solver="SCIP", sail_max_time=600, df_dict=None, antibiotic=None):
    """
    Runs the datasail algorithm on the distance matrix.
    Data is split into train, validation and test sets; splits are given in that order
    (e.g. [0.8, 0.1, 0.1]).

    If DataSAIL cannot produce a valid split, it is retried automatically with more
    relaxed epsilon/delta values (and, if stratification was requested, once more
    without stratification). If everything fails, no split files are written and
    info["fallback"] is True so that the caller can fall back to a random split.

    Returns
    -------
    (output_folder, info) where info = {"fallback": bool, "messages": [str, ...]}
    """

    dm = pd.read_csv(distance_matrix, sep="\t", index_col=0, header=0)
    epsilon, delta = float(epsilon), float(delta)

    if df_dict is not None:
        output_folder = os.path.join(output_folder, antibiotic)
    os.makedirs(output_folder, exist_ok=True)

    relaxed = [(e, d) for e, d in [(0.2, 0.2), (0.3, 0.3), (0.5, 0.5)] if e > epsilon or d > delta]
    attempts = [(epsilon, delta)] + relaxed
    strat_options = [df_dict[antibiotic]] if df_dict is not None else [None]
    if df_dict is not None:
        strat_options.append(None)

    messages = []
    assignment = None
    for strat in strat_options:
        for eps, dlt in attempts:
            label = f"epsilon={eps}, delta={dlt}, stratified={strat is not None}"
            try:
                assignment = _run_datasail_once(dm, distance_matrix, splits, max_time, cpus, eps, dlt, solver, strat)
                messages.append(f"DataSAIL split succeeded with {label}.")
                break
            except BaseException as e:
                if isinstance(e, KeyboardInterrupt):
                    raise
                messages.append(f"DataSAIL split failed with {label}: {type(e).__name__}: {e}")
        if assignment is not None:
            break

    if assignment is None:
        messages.append("DataSAIL could not split the data with any setting. Falling back to a random split.")
        return output_folder, {"fallback": True, "messages": messages}

    with open(f"{output_folder}/splits.tsv", "w") as ofile:
        for key in assignment:
            ofile.write(f"{key}\t{assignment[key]}\n")

    for name in ("train", "validation", "test"):
        with open(f"{output_folder}/{name}.tsv", "w") as ofile:
            for key in assignment:
                if assignment[key] == name:
                    ofile.write(f"{key}\n")

    return output_folder, {"fallback": False, "messages": messages}
