#!/usr/bin/env python3
import argparse
import sys
import logging
from pathlib import Path

import pandas as pd
import numpy as np
import pyteomics.auxiliary as aux
import warnings
import ast
import os, re, subprocess

#python msfragger_prepare_to_fdrbench.py -d ./msfragger_ms2r/PXD002057/PXD002057-canon/ \
# -out ./msfragger_ms2r/PXD002057/PXD002057-canon/ \
# -a /mnt/d/vasv1101/Documents_discC/pide_reanalysis/entrapment/entrapment-concat-fasta/entrapment-concat-fasta/Human_2023_01_canonical_ionbot_db/annotated_entrapment_fasta.csv \
# -r Rscript -s Run_group_walk_tppfragpipe.R \
# -v

# Ignore pandas DtypeWarning
warnings.filterwarnings("ignore", category=pd.errors.DtypeWarning)

class EntrapmentPreprocessFragPipe:
    def __init__(self, ms2r_path: Path, anndf: pd.DataFrame):
        self.ms2r_path = ms2r_path
        self.df: pd.DataFrame | None = None
        self.anndf: pd.DataFrame = anndf
        self._load()
        # Score used for peptide-level selection and q-values.
        # 'pep' = posterior error probability -> LOWER is better.
        self.key = "pep"
        self.higher_is_better = False

    def _load(self):
        try:
            self.df = pd.read_csv(self.ms2r_path, sep="\t")
        except Exception as e:
            logging.error("Failed to load ms2out PSM file '%s': %s", self.ms2r_path, e)
            raise

    @staticmethod
    def load_annotation(ann_path: Path) -> pd.DataFrame:
        try:
            anndf = pd.read_csv(str(ann_path))
            anndf["isCanonical"] = anndf.peptide_class.apply(
                lambda x: x.split('_')[1] if '_' in x else x
            )
            anndf["isCanonical"] = anndf["isCanonical"].replace(
                {"Canon":"Canonical","NonCanon":"NonCanonical","Contam":"Contam"}
            )
            anndf['proteins'] = anndf['proteins'].apply(
                lambda x: ast.literal_eval(x) if not pd.isna(x) else np.nan
            )
            #remove!
            #anndf["entrapment_proteins"] = anndf.apply(
            #    lambda x: ";".join(x.proteins)+x.peptide_type
            #    if isinstance(x.proteins,list) else np.nan, axis=1
            #)
            return anndf
        except Exception as e:
            logging.error("Failed to load peptides annotation file '%s': %s", ann_path, e)
            raise

    @staticmethod
    def classify_leadprot(x) -> str:
        x=x.replace("decoy_","")
        if 'CONTAMINANT' in x.upper():
            return 'Contam'
        elif x.startswith('II_') or x.startswith('IP_'):
            return 'NonCanon'
            # Ensembl is canonical
        else:
            return 'Canon'
    @staticmethod
    def is_peptide_canonical(x) -> str:
        '''x is the list of protein classes'''
        if np.array([_=='Contam' for _ in x]).any():
            return 'Contam'
        if np.array([_=='Canon' for _ in x]).any():
            return 'Canonical'
        return 'NonCanonical'
    @staticmethod
    def is_target(x) -> bool:
        return not 'decoy_' in x
    @staticmethod
    def mask_in_fdrbench(x) -> bool:
        '''mask decoys and contaminants'''
        return 'CONTAMINANT' in x.upper() or 'decoy_' in x

    # Unimod accessions treated as expected: 4 = Carbamidomethyl, 1 = Acetyl, 35 = Oxidation
    EXPECTED_UNIMOD = {"4", "1", "35"}
    _MOD_RE = re.compile(r"\[([^\]]+)\]")
    _UNIMOD_RE = re.compile(r"^(?:U|UNIMOD):(\d+)$", re.IGNORECASE)

    def classify_mods(self, row) -> str:
        '''Classify by the bracketed modifications in the ProForma peptidoform:
        only [U:4]/[U:1]/[U:35] -> Expected; only other mods -> Unexpected;
        both -> Expected;Unexpected; no mods -> Unmodified.'''
        mods = self._MOD_RE.findall(str(row.peptidoform))
        if not mods:
            return 'Unmodified'
        has_expected = has_unexpected = False
        for mod in mods:
            m = self._UNIMOD_RE.match(mod.strip())
            if m and m.group(1) in self.EXPECTED_UNIMOD:
                has_expected = True
            else:
                has_unexpected = True
        if has_expected and has_unexpected:
            return 'Expected;Unexpected'
        return 'Expected' if has_expected else 'Unexpected'


    def custom_subgroup_filter(self,df,key):
        filtered_subgroups = []
        for _,subdf in df.groupby('FDRGroup').__iter__():
            tmp = aux.target_decoy.qvalues(subdf, key=key, reverse=self.higher_is_better, is_decoy=subdf.isTarget==False,
                                        formula=1, full_output=True, q_label=f'custom_q_{key}')
            filtered_subgroups.append(tmp)

        return pd.concat(filtered_subgroups, ignore_index=True)

    def _validate_columns(self, df):
        required_cols = ("peptidoform", "peptide", "protein", "pep")
        missing = [c for c in required_cols if c not in df.columns]
        if missing:
            logging.error("Missing required columns %s in '%s'; aborting.", missing, self.ms2r_path)
            return False
        if df.empty:
            logging.warning("Input DataFrame is empty for '%s'. Nothing to do.", self.ms2r_path)
            return False
        return True

    def _move_to_peptide_level(self, df, key):
        """Keep the best-scoring PSM per peptide (direction set by self.higher_is_better)."""
        n_psm = len(df)
        df = df.sort_values(key, ascending=not self.higher_is_better)
        # Remove duplicates (work on peptide level).
        # Peptide score has to correspond to best PSM score.
        # As PSMs are prior sorted by score - it works.
        df = df.groupby("peptide", as_index=False).first()
        n_pep = len(df)
        logging.info(f"PSM -> peptides number : {n_psm} -> {n_pep}")
        return df

    def _assign_target_decoy(self, df):
        try:
            #df["isTarget"] = df.protein.apply(lambda x: all(self.is_target(_) for _ in x))
            df["isTarget"] = df.peptide_header_class.apply(lambda x: x!='Decoy' if isinstance(x,str) else True)
            n_targets = df["isTarget"].sum()
            n_decoys = (~df["isTarget"]).sum()
            logging.info("Target/decoy breakdown: %d targets, %d decoys.", int(n_targets), int(n_decoys))
            if n_targets == 0 or n_decoys == 0:
                logging.warning("Only one class present; FDR estimation may be unreliable.")
            return True
        except Exception as e:
            logging.exception("Error during target/decoy assignment: %s", e)
            return False

    def _compute_global_qvalues(self, df, key):
        try:
            df_out = aux.target_decoy.qvalues(
                df, key=key, reverse=self.higher_is_better,
                is_decoy=(df.isTarget == False),
                q_label=f"global_q_{key}", formula=1, full_output=True
            )
            return df_out
        except Exception as e:
            logging.exception("Failed to compute global q-values: %s", e)
            return None

    def _classify_protein_and_mods(self, df, anndf):
        try:
            #df["protein_classes"] = df.protein.apply(lambda x: np.unique([self.classify_leadprot(_) for _ in x]))
            #df["isCanonical"] = df.protein_classes.apply(self.is_peptide_canonical)
            logging.info("Merge annotated fasta with ms2out PSMs by peptide sequence to identify peptides class.")
            df=df.merge(anndf[["sequence_x","isCanonical","peptide_header_class"]],left_on="peptide",right_on="sequence_x",how="left") #,"entrapment_proteins"
            #optionally drop 'sequence_x' column after merge
            df.drop(columns=["sequence_x"], inplace=True)
            # --- check mixed Canonical/NonCanonical peptides before deduplication ---
            canonical_mask = df["isCanonical"] == "Canonical"
            noncanonical_mask = df["isCanonical"] == "NonCanonical"

            peptides_with_canon = set(df.loc[canonical_mask, "peptide"])
            peptides_with_noncanon = set(df.loc[noncanonical_mask, "peptide"])
            mixed_peptides = peptides_with_canon.intersection(peptides_with_noncanon)

            n_mixed = len(mixed_peptides)
            if n_mixed > 0:
                logging.info(
                    f"{n_mixed} peptides were annotated as both Canonical and NonCanonical "
                    f"before deduplication (keeping Canonical)."
                )

            # --- assign priority between Canonical, NonCanonical, Contam ---
            priority_map = {"Canonical": 2, "NonCanonical": 1, "Contam": 0}
            df["canonical_priority"] = df["isCanonical"].map(priority_map).fillna(-1)

            # --- deduplicate: keep the best canonical status per peptide ---
            before_dedup = len(df)
            df = df.sort_values(["peptide", "canonical_priority"], ascending=[True, False])
            df = df.drop_duplicates(subset=["peptide", "spectrum_id"], keep="first")
            after_dedup = len(df)
            dropped = before_dedup - after_dedup
            logging.info(f"Dropped {dropped} duplicated rows {round((dropped/before_dedup)*100,4)}% (Canonical preferred over NonCanonical).")


            n_canon = len(df[df["isCanonical"]=="Canonical"])
            n_noncanon = len(df[df["isCanonical"]=="NonCanonical"])
            n_cantom = len(df[df["isCanonical"]=="Contam"])
            logging.info("Classes breakdown: %d Canon, %d NonCanon, %d Contam.", int(n_canon), int(n_noncanon), int(n_cantom))

            df["isModified"] = df.apply(self.classify_mods, axis=1)
            invalid = df[~df["isCanonical"].isin(["Canonical", "NonCanonical", "Contam"])].shape[0]
            if invalid:
                logging.warning("%d rows have invalid 'isCanonical' values.", invalid)
            return df
        except Exception as e:
            logging.exception("Error classifying proteins/modifications: %s", e)
            return False

    def _filter_custom_subgroups(self, df, key):
        try:
            return self.custom_subgroup_filter(df, key)
        except Exception as e:
            logging.exception("custom_subgroup_filter failed: %s", e)
            return None

    def _add_hybrid_scores(self, df2, key):
        try:
            if f"custom_q_{key}" not in df2.columns or f"global_q_{key}" not in df2.columns:
                logging.error(f"Missing 'custom_q_{key}' or 'global_q_{key}' for hybrid scoring.")
                return False
            df2[f"glob_cust_hybrid_{key}"] = df2.apply(
                lambda x: x[f"custom_q_{key}"] if x.isCanonical == "NonCanonical" else x[f"global_q_{key}"], axis=1
            )
            return True
        except Exception as e:
            logging.exception("Error computing hybrid scores: %s", e)
            return False

    def _prepare_group_walk(self, df2):
        try:
            df2["FDRGroup"] = df2.isCanonical.astype(str) #+ "_" + df2.isModified.astype(str)
            return True
        except Exception as e:
            logging.exception("Error preparing Group-walk grouping: %s", e)
            return False

    def _mark_psms_to_remove(self, df2):
        try:
            #df2["remove"] = df2.protein.apply(lambda x: any(self.mask_in_fdrbench(_) for _ in x))
            df2["remove"] = df2.peptide_header_class.apply(lambda x: isinstance(x,str))
            return True
        except Exception as e:
            logging.exception("Error applying FDRBench mask: %s", e)
            return False

    def _log_summary(self, df2):
        total = len(df2)
        removed = df2["remove"].sum()
        logging.info("Prepared %d PSMs for FDRBench; %d marked for removal (%.1f%%).", total, int(removed), 100 * removed / total if total else 0)
        nulls = df2[[colbase+f"_{self.key}" for colbase in ["global_q", "custom_q", "glob_cust_hybrid"]] ].isna().sum()
        logging.debug("Null counts in q-value columns: %s", nulls.to_dict())

    def run_groupwalk(self, r_path, script_path, input_path):
        logging.debug("GroupWalk run start...")
        dataset_dir=input_path.parent
        working_dir=script_path.parent
        file_name=input_path.name
        _ = subprocess.run([r_path, script_path, dataset_dir, working_dir,
                            file_name])


    def prepare_to_fdrbench(self):
        if self.df is None:
            raise RuntimeError("DataFrame not loaded")

        df = self.df.copy()
        anndf=self.anndf.copy()

        if not self._validate_columns(df):
            return False

        df = self._classify_protein_and_mods(df, anndf)
        if df is False:
            return False

        df = self._move_to_peptide_level(df, self.key)

        if not self._assign_target_decoy(df):
            return False

        if not self._prepare_group_walk(df):
            return False

        df = self._compute_global_qvalues(df,self.key)

        if df is None:
            return False

        df = self._filter_custom_subgroups(df,self.key)

        if df is None:
            return False

        if not self._add_hybrid_scores(df,self.key):
            return False

        if not self._mark_psms_to_remove(df):
            return False

        self._log_summary(df)

        return df


def find_ms2r_files(directory: Path) -> list[Path]:
    return sorted(directory.glob("*_ms2out.psms.tsv"))

def output_name(ms2r_path: Path) -> str:
    """<sample>_<db>_ms2out.psms.tsv -> <db>-<sample lowercased>_prep.csv (same as tpp_*)."""
    path_cards = str(ms2r_path.stem).split("_")
    return path_cards[-2] + "-" + "_".join(path_cards[:-2]).lower() + "_prep.csv"

def parse_args():
    parser = argparse.ArgumentParser(
        description="Prepare MSFragger ms2out PSM (.psms.tsv) output to FDRBench run. Calculate FDR and mask decoys/contaminants."
    )
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument(
        "--ms2r", "--pepxml", "-f",
        dest="ms2r",
        type=Path,
        help="Path to a single *_ms2out.psms.tsv file to process."
    )
    group.add_argument(
        "--working-dir", "-d",
        type=Path,
        help="Directory containing one or more *_ms2out.psms.tsv files to process."
    )
    parser.add_argument(
        "--out-dir", "-out", required=True,
        type=Path,
        help="Directory where to save preprocessed files."
    )
    parser.add_argument(
        "--ann-path", "-a", required=True,
        type=Path,
        help="Database annotation file with peptide sequence and peptide_class information."
    )
    parser.add_argument(
        "--r-path", "-r", required=True,
        type=Path,
        help="Path to r executable."
    )
    parser.add_argument(
        "--script-path", "-s", required=True,
        type=Path,
        help="Path to Run_group_walk.R. Note, Group_walk.R file has to be in the same directory."
    )
    parser.add_argument(
        "--verbose", "-v",
        action="store_true",
        help="Enable verbose logging."
    )

    return parser.parse_args()

def setup_logging(verbose: bool, log_file: Path | None = None):
    handlers = []
    fmt = "%(asctime)s %(levelname)s: %(message)s"
    if log_file:
        fh = logging.FileHandler(log_file)
        fh.setFormatter(logging.Formatter(fmt))
        handlers.append(fh)
    sh = logging.StreamHandler(sys.stderr)
    sh.setFormatter(logging.Formatter(fmt))
    handlers.append(sh)
    level = logging.DEBUG if verbose else logging.INFO
    logging.basicConfig(level=level, handlers=handlers, force=True)

def main():
    args = parse_args()

    # determine where to write the log: next to the input file(s)
    if args.ms2r:
        if not args.ms2r.exists():
            logging.error("Specified ms2out file does not exist: %s", args.ms2r)
            sys.exit(1)
        log_dir = args.ms2r.parent
        ms2r_paths = [args.ms2r]
    else:
        if not args.working_dir.is_dir():
            logging.error("Working directory is not a directory or does not exist: %s", args.working_dir)
            sys.exit(1)
        log_dir = args.working_dir
        ms2r_paths = find_ms2r_files(args.working_dir)
        if not ms2r_paths:
            logging.error("No ms2out.psms.tsv files found in directory: %s", args.working_dir)
            sys.exit(1)

    log_path = log_dir / "entrapment_preprocess.log"
    setup_logging(args.verbose, log_file=log_path)

    logging.debug("Parsed arguments: %s", args)

    if not args.out_dir.exists():
        logging.info("Output directory does not exist. Creating: %s", args.out_dir)
        args.out_dir.mkdir(parents=True, exist_ok=True)
    elif not args.out_dir.is_dir():
        logging.error("Specified output path exists but is not a directory: %s", args.out_dir)
        sys.exit(1)

    # Load annotation once
    if not args.ann_path.exists():
        logging.error("The annotation file does not exist %s", args.ann_path)
        sys.exit(1)
    anndf = EntrapmentPreprocessFragPipe.load_annotation(args.ann_path)

    any_failed = False
    for ms2r_path in ms2r_paths:
        try:
            preprocessor = EntrapmentPreprocessFragPipe(ms2r_path, anndf)
            df_prepped = preprocessor.prepare_to_fdrbench()
            if df_prepped is False:
                logging.error("Preprocessing returned no data for %s; skipping.", ms2r_path)
                any_failed = True
                continue
            output_path = args.out_dir / output_name(ms2r_path)
            df_prepped.to_csv(output_path, index=False)
            open(args.out_dir / ".tracker", "w").close() #creat empty file to guid snakemake
            logging.info("Wrote preprocessed output to %s", output_path)
            try:
                preprocessor.run_groupwalk(args.r_path, args.script_path, output_path)
                logging.info("Wrote group-walk output to %s", "groupwalk_output_"+output_path.name)
            except Exception:
                logging.exception("Exception while runing group-walk for '%s'", output_path)
                any_failed = True
        except Exception:
            logging.exception("Exception while preprocessing '%s'", ms2r_path)
            any_failed = True

    if any_failed:
        logging.error("One or more preprocessing files failed.")
        sys.exit(2)



if __name__ == "__main__":
    main()