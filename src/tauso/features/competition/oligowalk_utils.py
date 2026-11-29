import logging
import multiprocessing
import os
import subprocess
import tempfile
from concurrent.futures import ProcessPoolExecutor

logger = logging.getLogger(__name__)

import pandas as pd
from tqdm import tqdm

from tauso.data.consts import ASO_SEQUENCE, CANONICAL_GENE_NAME

from ...util import dna_to_rna, get_antisense_rna

# =====================================================================
# MULTIPROCESSING GLOBALS
# =====================================================================
FLAGS_DEFAULT = ("-m", "1")
"""RNA oligomer parameters; the target is scored unfolded, so OW_Break_Target is 0 for every ASO."""

FLAGS_DNA_TARGET_STRUCTURE = ("-d", "-m", "2", "-s", "2")
"""DNA oligomer parameters; the target is refolded with the partition function after the oligo binds."""

_WORKER_GENE_DATA: dict = {}
_WINDOW_SIZE = 800
_DATAPATH = ""
_FLAGS = FLAGS_DEFAULT


def _init_worker(gene_data, window_size, datapath, flags=FLAGS_DEFAULT):
    """Initializes global variables once per worker process."""
    global _WORKER_GENE_DATA, _WINDOW_SIZE, _DATAPATH, _FLAGS
    _WORKER_GENE_DATA = gene_data
    _WINDOW_SIZE = window_size
    _DATAPATH = datapath
    _FLAGS = flags


# =====================================================================
# HELPER FUNCTIONS
# =====================================================================


def _infer_datapath():
    """Infers RNAstructure DATAPATH from environment or Conda prefix."""
    if "DATAPATH" in os.environ:
        return os.environ["DATAPATH"]

    # Check active conda environment
    conda_prefix = os.environ.get("CONDA_PREFIX")
    if conda_prefix:
        candidate = os.path.join(conda_prefix, "share", "rnastructure", "data_tables")
        # RNAstructure often expects a trailing slash
        if os.path.isdir(candidate):
            return candidate + "/"

    raise OSError("Could not infer DATAPATH. Please set the DATAPATH environment variable.")


def get_target_site_seq(aso_seq_str):
    """Converts ASO to its mRNA target site (reverse complement, RNA/U alphabet)."""
    clean_seq = "".join(c for c in str(aso_seq_str) if c.isalpha()).upper()
    return get_antisense_rna(clean_seq)


def _run_single_aso_worker(row_tuple):
    """Core logic to run OligoWalk for one row."""
    idx, row = row_tuple

    metrics: dict[str, float | str | None] = {
        "OW_Overall": None,
        "OW_Duplex": None,
        "OW_Tm": None,
        "OW_Break_Target": None,
        "OW_Intra_Oligo": None,
        "error": None,
    }

    aso_seq = row.get(ASO_SEQUENCE)
    gene_name = row.get(CANONICAL_GENE_NAME)

    # 1. Validation
    if not gene_name or gene_name not in _WORKER_GENE_DATA:
        metrics["error"] = "Gene missing"
        return idx, metrics

    try:
        # full_mrna is DNA (T) for some genes, RNA (U) for others -> normalize to U.
        full_target_seq = dna_to_rna(_WORKER_GENE_DATA[gene_name].full_mrna)
    except AttributeError:
        metrics["error"] = "No mRNA seq"
        return idx, metrics

    target_site = get_target_site_seq(aso_seq)

    # 2. Find Window
    target_idx = full_target_seq.find(target_site)
    if target_idx == -1:
        metrics["error"] = "Site not found"
        return idx, metrics

    start = max(0, target_idx - _WINDOW_SIZE // 2)
    end = min(len(full_target_seq), target_idx + len(target_site) + _WINDOW_SIZE // 2)
    window_seq = full_target_seq[start:end]
    expected_pos = (target_idx - start) + 1

    # 3. Prepare Files (Use PID to avoid worker collisions)
    pid = os.getpid()
    with tempfile.NamedTemporaryFile(mode="w", delete=False, suffix=f"_{pid}.fasta") as tmp_in:
        tmp_in.write(f">window\n{window_seq}\n")
        tmp_in_name = tmp_in.name
    tmp_out_name = tmp_in_name + ".out"

    # 4. Run Tool
    # -ss/-se bound the scan to the ASO's own start position; -se is the end of the last oligo.
    cmd = [
        "OligoWalk",
        tmp_in_name,
        tmp_out_name,
        *_FLAGS,
        "-l",
        str(len(aso_seq)),
        "-ss",
        str(expected_pos),
        "-se",
        str(expected_pos + len(aso_seq) - 1),
    ]

    my_env = os.environ.copy()
    my_env["DATAPATH"] = _DATAPATH

    try:
        subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, env=my_env)

        # 5. Parse Output
        if os.path.exists(tmp_out_name):
            with open(tmp_out_name, "r") as f:
                for line in f:
                    parts = line.split()
                    if len(parts) < 7 or not parts[0].isdigit():
                        continue

                    if int(parts[0]) == expected_pos:
                        metrics["OW_Overall"] = float(parts[2])
                        metrics["OW_Duplex"] = float(parts[3])
                        metrics["OW_Tm"] = float(parts[4])
                        metrics["OW_Break_Target"] = float(parts[5])
                        metrics["OW_Intra_Oligo"] = float(parts[6])
                        break
        else:
            metrics["error"] = "Output file missing"

        if metrics["OW_Overall"] is None and metrics["error"] is None:
            metrics["error"] = f"Pos {expected_pos} not in report"

    except Exception as e:
        metrics["error"] = str(e)
    finally:
        # 6. Cleanup
        if os.path.exists(tmp_in_name):
            os.remove(tmp_in_name)
        if os.path.exists(tmp_out_name):
            os.remove(tmp_out_name)

    return idx, metrics


def populate_oligowalk(
    df: pd.DataFrame,
    gene_data: dict,
    window_size: int = 800,
    num_workers: int | None = None,
    flags: tuple[str, ...] = FLAGS_DEFAULT,
):
    """
    Runs OligoWalk sequentially across a DataFrame and appends the features.

    Args:
        df (pd.DataFrame): Input dataframe containing sequences and genes.
        gene_data (dict): Mapping of gene names to gene objects.
        window_size (int): Size of the mRNA window to query.
        num_workers (int): Cores to use (Defaults to cpu_count - 2).
        flags (tuple[str, ...]): OligoWalk options for oligomer type and target structure,
            e.g. FLAGS_DEFAULT or FLAGS_DNA_TARGET_STRUCTURE.

    Returns:
        tuple: (updated_dataframe, list_of_new_features)
    """
    new_features = ["OW_Overall", "OW_Duplex", "OW_Tm", "OW_Break_Target", "OW_Intra_Oligo", "error"]

    if df.empty:
        return df, new_features

    if num_workers is None:
        num_workers = max(1, multiprocessing.cpu_count() - 2)

    datapath = _infer_datapath()
    logger.info("Inferred DATAPATH: %s", datapath)
    logger.info("Running OligoWalk on %d candidates using %d parallel workers...", len(df), num_workers)

    # Convert dataframe rows to list of tuples (idx, dict)
    rows_to_process = [(idx, row.to_dict()) for idx, row in df.iterrows()]
    results_dict = {}

    # Execute Parallel Pool
    with ProcessPoolExecutor(
        max_workers=num_workers, initializer=_init_worker, initargs=(gene_data, window_size, datapath, flags)
    ) as executor:
        for idx, metrics in tqdm(
            executor.map(_run_single_aso_worker, rows_to_process), total=len(rows_to_process), desc="OligoWalk Progress"
        ):
            results_dict[idx] = metrics

    # Build results dataframe and join back
    results_df = pd.DataFrame.from_dict(results_dict, orient="index")
    updated_df = df.join(results_df)

    return updated_df, new_features
