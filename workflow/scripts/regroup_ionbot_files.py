import os, re, subprocess
import pandas as pd
from pathlib import Path
import pyteomics.auxiliary as aux

_SAMPLE_RE = re.compile(r"^(?P<sample>.+?)(?:-closed)?-(?P<db>[^-]+)-pep-")

def parse_file_info(filepath: str):
    """
    Parse a path into (search_type, database, pxd, sample_name).

    Works for a sample folder or any file inside it, e.g.
      .../PXD056493-closed-openprot-pep-entrap/.../U2OS_UBI_WT_R1-closed-openprot-pep-entrap
      .../PXD056493.v0.11.4-openprot-pep-entrap/.../U2OS_UBI_WT_R1-openprot-pep-entrap/peptide.tsv
    The sample is taken from the deepest path component matching
    <sample>[-closed]-<database>-pep-..., skipping the PXD-named folders.
    """
    parts = Path(filepath).parts
    full = str(filepath)

    search_type = "ClosedSearch" if "-closed-" in full else "OpenSearch"
    database = pxd = sample_name = ""

    # --- Sample name + database: deepest non-PXD component with the pattern ---
    for part in reversed(parts):
        if part.startswith("PXD"):
            continue
        m = _SAMPLE_RE.match(part)
        if m:
            sample_name = m.group("sample")
            database = m.group("db").lower()
            break
    else:
        # Fallback: older naming like <sample>-pep-canon-...
        m_db = re.search(r"pep-(canon|open|trembl)", full, re.IGNORECASE)
        if m_db:
            database = m_db.group(1).lower()
        m_s = re.match(r"^(.+?)(?=-pep)", parts[-1])
        if m_s:
            sample_name = m_s.group(1)

    # --- PXD code (first match in path) ---
    m_pxd = re.search(r"(PXD\d+)", full)
    if m_pxd:
        pxd = m_pxd.group(1)

    return search_type, database, pxd, sample_name

def custom_subgroup_filter(df,key):
    filtered_subgroups = []
    for  _,subdf in df.groupby('FDRGroup').__iter__():
        tmp = aux.target_decoy.qvalues(subdf, key=key, reverse=True, is_decoy=subdf.isTarget==False,
                                    formula=1, full_output=True, q_label=f'groupwise_qvalue')
        filtered_subgroups.append(tmp)

    return pd.concat(filtered_subgroups, ignore_index=True)

RAW_DIR = snakemake.params["raw_dir"]
DATA_DIR = snakemake.params["data_dir"]
GROUPWALK_R = snakemake.params["groupwalk_script"]
GROUPWALK_WD = "/".join(GROUPWALK_R.split("/")[:-1])
print("START REGROUPING")
print(RAW_DIR, DATA_DIR)
qval_score='psm_score'
for root, dirs, files in os.walk(RAW_DIR):
    if any("group-walk-input.csv" in f or "group-walk-output.csv" in f and 'entrap' in root for f in files):
        print("FOUND CSV!!!")
        #print(root, dirs,files)
        for file in files:
            if file == "group-walk-input.csv" or "group-walk-output.csv" in file:
                print(file)
                file_in=os.path.join(root,file)
                search_type, database, pxd, sample_name = parse_file_info(file_in)
                print(search_type, database, pxd, sample_name)
                # go to peptide level
                data = pd.read_csv(file_in)
                try:
                    data.drop(['q-value','custom_q'],axis=1,inplace=True) # drop PSM-level q-values
                except KeyError:
                    data.drop(['q.value','custom_q', 'group_qval'],axis=1,inplace=True)
                data.drop(['FDRGroup'],axis=1,inplace=True) # drop old FDRGroup (with isMod)
                data['FDRGroup'] = data.isCanonical # new
                print(data['FDRGroup'].value_counts())
                data = data.sort_values(qval_score,ascending=False)
                data = data.groupby("database_peptide", as_index=False).first()
                data = data.sort_values(qval_score,ascending=False)
                # compute global q-value
                data = aux.target_decoy.qvalues(
                    data, key=qval_score, reverse=True,
                    is_decoy=(data.isTarget == False),
                    q_label=f"global_qvalue", formula=1, full_output=True
                )
                # compute custom q-value
                data = custom_subgroup_filter(data, qval_score)
                # save - intermediate to raw dir
                IN = os.path.join(root,"group-walk-input-vv-pep.csv")
                OUT = os.path.join(root,"group-walk-output-vv-pep.csv") 
                # save to raw dir
                data.to_csv(IN)
                # compute group-walk (get Enrico code)
                print("GroupWalk run start...")
                cmd = f"module load r/4.5.0 && Rscript {GROUPWALK_R} {GROUPWALK_WD} {IN} {OUT}"
                # Run inside bash shell
                subprocess.run(cmd, shell=True, executable='/bin/bash', check=True)
                # read Group-Walk input - QC
                data_gw = pd.read_csv(OUT)
                print(f'{search_type}, {database}, {pxd}, {sample_name} : "group_qval" column is present {"group_qval" in data_gw.columns.tolist()}')
                # save to data dir
                dir_out=os.path.join(DATA_DIR, f"{search_type}", f"{pxd}-{database}")
                file_out= os.path.join(dir_out, f"{sample_name}.csv")
                os.makedirs(dir_out, exist_ok=True)
                data_gw.to_csv(file_out)
                print("Regrouping run OK")
    # elif any("ionbot.first.csv" in f and 'entrap' in root for f in files):
    #     print("SELCT PEPTIDE FILE")
    #     print("Calculate global_qvalue")
    #     print("Mark FDRgroup")
    #     for file in files:
    #         if file == "ionbot.first.csv":
    #             file_in=os.path.join(root,file)
    #             search_type, database, pxd, sample_name = parse_file_info(file_in) # TODO: check if works
    #             print(search_type, database, pxd, sample_name)
    #             # go to peptide level
    #             data = pd.read_csv(file_in)
    #             data.entrap_proteins = data.entrap_proteins.fillna('x|contaminant|x')
    #             data.proteins = data.entrap_proteins.str.split(';', regex=False)
    #             data.proteins = data.proteins.apply(lambda x: x[:50] if len(x)>50 else x)    
    #             data.proteins = data.proteins.apply(lambda x: [_.split('|')[1] for _ in x])
    #             data['protein_classes'] = data.proteins.apply(lambda x: np.unique([classify_leadprot(_) for _ in x]))
    #             data['isCanonical'] = data.protein_classes.apply(is_peptide_canonical)
    #             data['FDRGroup'] = data.isCanonical
    #             data['isTarget'] = data.database.apply(lambda x: int(x=='T'))
    #             # compute global q-value
    #             data = aux.target_decoy.qvalues(
    #                 data, key=qval_score, reverse=True,
    #                 is_decoy=(data.isTarget == False),
    #                 q_label=f"global_qvalue", formula=1, full_output=True
    #             )
    #             OUT = os.path.join(root,"group-walk-output-vv-pep.csv") 
    #             dir_out=os.path.join(DATA_DIR, f"{search_type}", f"{pxd}-{database}")
    #             file_out= os.path.join(dir_out, f"{sample_name}.csv")
    #             os.makedirs(dir_out, exist_ok=True)
    #             data.to_csv(file_out)