#!/usr/bin/env bash
# setup_bioemu_hpcc_run8.sh
# One-shot script to:
#  1) create run folder + p1..p8 structure
#  2) create/activate conda env + install bioemu
#  3) write 8 FASTA files (amino-acid sequences)
#  4) write SBATCH job to run BioEmu on all 8 (outputs .npz)
#  5) write SBATCH job to convert .npz -> .pdb for PyMOL (outputs .pdb)
#  6) optionally submit jobs (if you provide a partition name)

set -euo pipefail

# -------- User-configurable --------
BASEDIR="${BASEDIR:-$SCRATCH/bioemu_run8}"
ENVNAME="${ENVNAME:-bioemu}"
PYVER="${PYVER:-3.11}"
NUM_SAMPLES="${NUM_SAMPLES:-200}"

# If you want auto-submit, set PARTITION before running:
#   export PARTITION=general-long-gpu   (example)
# or run:
#   PARTITION=general-long-gpu ./setup_bioemu_hpcc_run8.sh
PARTITION="${PARTITION:-}"

# -------- Helpers --------
say() { echo -e "\n==> $*\n"; }

# -------- Step 1: folders --------
say "Creating folder structure in: $BASEDIR"
mkdir -p "$BASEDIR"/{logs,cache,colabfold}
cd "$BASEDIR"

mkdir -p p1 p2 p3 p4 p5 p6 p7 p8
mkdir -p p1/out p2/out p3/out p4/out p5/out p6/out p7/out p8/out
mkdir -p p1/pdb p2/pdb p3/pdb p4/pdb p5/pdb p6/pdb p7/pdb p8/pdb

# -------- Step 2: conda + install bioemu --------
say "Loading Miniforge3 + creating/activating conda env ($ENVNAME)"
module purge
module load Miniforge3

# Create env only if missing
if ! conda env list | awk '{print $1}' | grep -qx "$ENVNAME"; then
  conda create -n "$ENVNAME" "python=$PYVER" -y
fi
conda activate "$ENVNAME"

python3 -m pip install -U pip
python3 -m pip install -U bioemu
python3 -c "import bioemu; print('bioemu OK')"

# -------- Step 3: caches --------
say "Setting cache dirs in SCRATCH (recommended on HPCC)"
export BIOEMU_COLABFOLD_DIR="$BASEDIR/colabfold"
export HF_HOME="$BASEDIR/cache"
export TRANSFORMERS_CACHE="$BASEDIR/cache"
mkdir -p "$BIOEMU_COLABFOLD_DIR" "$HF_HOME"

# -------- Step 4: write FASTAs --------
say "Writing FASTA files to p1..p8/seq.fasta"

cat > p1/seq.fasta <<'EOF'
>p1_RIXI
AGKTGQMTVFWGRNKNEGTLKETCDTGLYTTVVISFYSVFGHGRYWGDLSGHDLRVIGADIKHCQSKNIFVFLSIGGAGKDYSLPTSKSAADVADNIWNAHMDGRRPGVFRPFGDAAVDGIDFFIDQGAPDHYDDLARNLYAYNKMYRARTPVRLTATVRCAFPDPRMKKALDTKLFERIHVRFYDDATCSYNHAGLAGVMAQWNKWTARYPGSHVYLGLAAANVPGKNDNVFIKQLYYDLLPNVQKAKNYGGIMLWDRFYDKQTGYGKTVKYWA
EOF

cat > p2/seq.fasta <<'EOF'
>p2_PGIP2
ELCNPQDKQALLQIKKDLGNPTTLSSWLPTTDCCNRTWLGVLCDTDTQTYRVNNLDLSGLNLPKPYPIPSSLANLPYLNFLYIGGINNLVGPIPPAIAKLTQLHYLYITHTNVSGAIPDFLSQIKTLVTLDFSYNALSGTLPPSISSLPNLVGITFDGNRISGAIPDSYGSFSKLFTSMTISRNRLTGKIPPTFANLNLAFVDLSRNMLEGDASVLFGSDKNTQKIHLAKNSLAFDLGKVGLSKNLNGLDLRNNRIYGTLPQGLTQLKFLHSLDVSFNNLCGEIPQGGNLQRFDVSAYANNKCLCGSPLPACT
EOF

cat > p3/seq.fasta <<'EOF'
>p3_OATP1B1
MDQNQHLNKTAEAQPSENKKTRYCNGLKMFLAALSLSFIAKTLGAIIMKSSIIHIERRFEISSSLVGFIDGSFEIGNLLVIVFVSYFGSKLHRPKLIGIGCFIMGIGGVLTALPHFFMGYYRYSKETNINSSENSTSTLSTCLINQILSLNRASPEIVGKGCLKESGSYMWIYVFMGNMLRGIGETPIVPLGLSYIDDFAKEGHSSLYLGILNAIAMIGPIIGFTLGSLFSKMYVDIGYVDLSTIRITPTDSRWVGAWWLNFLVSGLFSIISSIPFFFLPQTPNKPQKERKASLSLHVLETNDEKDQTANLTNQGKNITKNVTGFFQSFKSILTNPLYVMFVLLTLLQVSSYIGAFTYVFKYVEQQYGQPSSKANILLGVITIPIFASGMFLGGYIIKKFKLNTVGIAKFSCFTAVMSLSFYLLYFFILCENKSVAGLTMTYDGNNPVTSHRDVPLSYCNSDCNCDESQWEPVCGNNGITYISPCLAGCKSSSGNKKPIVFYNCSCLEVTGLQNRNYSAHLGECPRDDACTRKFYFFVAIQVLNLFFSALGGTSHVMLIVKIVQPELKSLALGFHSMVIRALGGILAPIYFGALIDTTCIKWSTNNCGTRGSCRTYNSTSFSRVYLGLSSMLRVSSLVLYIILIYAMKKKYQEKDINASENGSVMDEANLESLNKNKHFVPSAGADSETHCLEGSDEVDA
EOF

cat > p4/seq.fasta <<'EOF'
>p4_FLS2
QSFEPEIEALKSFKNGISNDPLGVLSDWTIIGSLRHCNWTGITCDSTGHVVSVSLLEKQLEGVLSPAIANLTYLQVLDLTSNSSFTGKIPAEIGKLTELQSLVLTENLLEGDIPAEIGNCSSLVQLELYDNQLTGKIPAELGNLVQLQALRIYKNKLTSSIPSSLFRLTQLTHLGLSENHLVGPISEEIGFLESLEVLTLHSNNFTGEFPQSITNLRNLTVLTVGFNNISGELPADLGLLTNLRNLSAHDNLLTGPIPSSISNCTGLKLLDLSHNQMTGEIPRGFGRMNLTFISIGRNHFTGEIPDDIFNCSNLETLSVADNNLTGTLKPLIGKLQKLRILQVSYNSLTGPIPREIGNLKDLNILYLHSNGFTGRIPREMSNLTLLQGLRMYSNDLEGPIPEEMFDMKLLSVLDLSNNKFSGQIPALFSKLESLTYLSLQGNKFNGSIPASLKSLSLLNTFDISDNLLTGTIPGELLASLKNMQLYLNFSNNLLTGTIPKELGKLEMVQEIDLSNNLFSGSIPRSLQACKNVFTLDFSQNNLSGHIPDEVFQGMDMIISLNLSRNSFSGEIPQSFGNMTHLVSLDLSSNNLTGEIPESLANLSTLKHLKLASNNLKGHVPESGVFKNINASDLMGNTDLCGSKKPLKPCTIKQKS
EOF

cat > p5/seq.fasta <<'EOF'
>p5_scFv_P
AAQPADIVLTQTPSSLPVSVGEKVTMTCKSSQTLLYSNNQKNYLAWYQQKPGQSPKLLISWAFTRKSGVPDRFTGSGSGTDFTLTIGSVKAEDLAVYYCQQYSNYPWTFGGGTRLEIKRGGGGSGGGGSGGGGSGGGGSEVQLQQSGPEVVKTGASVKISCKASGYSFTGYFINWVKKNSGKSPEWIGHISSSYATSTYNQKFKNKAAFTVDTSSSTAFMQLNSLTSEDSAVYYCVRSGNYEEYAMDYWGQGTSVTVSS
EOF

cat > p6/seq.fasta <<'EOF'
>p6_scFv_L
MDVLMTQTPLSLPVSLGDQASISCRSSQSIVHSNGNTYLEWYLQKPGQSPKLLIYKVSNRFSGVPDRFSGSGSGTDFTLKISRVEAEDLGVYYCFQGSHVPYTFGGGTKLEIKRGSKRGGGGSGGGGSGGGGSGGGGSEVKLEESGGGLVQPGGSMKLSCVASGFTFSNYWMNWVRQSPEKGLEWVAEIRLKSNNYATQYAESVKWRFTISRDDSKSSVYLQMNNLRAEDTGIYYCTRDYGNYVAYFDYWGQGTTVTVCSGS
EOF

cat > p7/seq.fasta <<'EOF'
>p7_scFab_P
NIVLTQSPASLAVSLGQRATISCRASESVDSYGNSFMHWYQQKPGQPPKLLIFLASNLESGVPPRFSGSGSRTDFTLTIDPVEADDAATYYCQQNNEDLRTFGGGTKLEIKRADAAPTVSIFPPSSEQLTSGGASVVCFLNNFYPKDINVKWKIDGSERQNGVLNSWTDQDSKDSTYSMSSTLTLTKDEYERHNSYTCEATHKTSTSPIVKSFNRNECGGSSGSGSGSTGTSSSGTGTSSAGTTGTPQSASTSGSAPQTSSAPGSSAGGTATAGASSGAEIQLQQSGPELVKPGASVKVSCKASGYAFTSYNMYWVKQSHGKSLEWIGYIDPKHGGTSYNQKFKGKATMTVDKSSNTANMHLNSLTSEDSAVYYCARMNYGSGYAMDYWGQGTSVTVSSAKTTPPSVYPLAPGSAAQTNSMVTLGCLVKGYFPEPVTVTWNSGSLSSGVHTFPAVLQSDLYTLSSSVTVPSSTWPSETVTCNVAHPASSTKVDKKIVPRDC
EOF

cat > p8/seq.fasta <<'EOF'
>p8_scFab_L
QSALTQPASVSGSPGQSITISCTGTSSDVGGYNYVSWYQQHPGKAPKLMIYGVTNRPSGVSNRFSGSKSGNTASLTISGLQAGDEADYYCSSYTSTRTPYVFGTGTKVEIKRTVAAPSVFIFPPSDEQLKSGTASVVCLLNNFYPREAKVQWKVDNALQSGNSQESVTEQDSKDSTYSLSSTLTLSKADYEKHKVYACEVTHQGLSSPVTKSFNRGECGGSSGSGSGSTGTSSSGTGTSSAGTTGTPQSASTSGSAPQTSSAPGSSAGGTATAGASSGAQVQLVESGGGLVQPGGSLRLSCAASGFTFSSYAMSWVRQAPGKGLEWVSAISGSGGSTYYADSVKGRFTISRDNSKNTLYLQMNSLRAEDTAVYYCARDPGLWDYYYGMDVWGQGTLVTVSSASTKGPSVFPLAPSSKSTSGGTAALGCLVKDYFPEPVTVSWNSGALTSSVHTFPAVLQSSGLYSLSSVVTVPSSSLGTQTYICNVNHKPSNTKVDKKAEPKSC
EOF

# -------- Step 5: write SBATCH run job --------
say "Writing SLURM job: run_bioemu_8.sbatch (outputs .npz to p*/out)"
cat > run_bioemu_8.sbatch <<EOF
#!/bin/bash --login
#SBATCH --job-name=bioemu8
#SBATCH --time=08:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --gpus=1
#SBATCH --output=logs/bioemu_%j.out
#SBATCH --error=logs/bioemu_%j.err

module purge
module load Miniforge3
conda activate $ENVNAME

export BIOEMU_COLABFOLD_DIR="$BASEDIR/colabfold"
export HF_HOME="$BASEDIR/cache"
export TRANSFORMERS_CACHE="$BASEDIR/cache"

NUM_SAMPLES=$NUM_SAMPLES

run_one () {
  folder="\$1"
  fasta="\$2"
  outdir="$BASEDIR/\${folder}/out"
  mkdir -p "\$outdir"
  echo "=== Running \${folder} ==="
  python3 -m bioemu.sample --sequence "\$fasta" --num_samples "\$NUM_SAMPLES" --output_dir "\$outdir"
}

run_one "p1" "$BASEDIR/p1/seq.fasta"
run_one "p2" "$BASEDIR/p2/seq.fasta"
run_one "p3" "$BASEDIR/p3/seq.fasta"
run_one "p4" "$BASEDIR/p4/seq.fasta"
run_one "p5" "$BASEDIR/p5/seq.fasta"
run_one "p6" "$BASEDIR/p6/seq.fasta"
run_one "p7" "$BASEDIR/p7/seq.fasta"
run_one "p8" "$BASEDIR/p8/seq.fasta"
EOF

# -------- Step 6: write SBATCH conversion job (.npz -> .pdb) --------
say "Writing SLURM job: convert_npz_to_pdb.sbatch (outputs .pdb to p*/pdb)"
cat > convert_npz_to_pdb.sbatch <<EOF
#!/bin/bash --login
#SBATCH --job-name=npz2pdb
#SBATCH --time=01:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --output=logs/npz2pdb_%j.out
#SBATCH --error=logs/npz2pdb_%j.err

set -euo pipefail

module purge
module load Miniforge3
conda activate $ENVNAME

cd "$BASEDIR"
mkdir -p logs

python3 - <<'PY'
import os, glob, re
import numpy as np

ATOM37 = [
" N  "," CA "," C  "," O  "," CB "," CG "," CG1"," CG2"," CD "," CD1"," CD2"," CE "," CE1"," CE2"," CE3"," CZ "," CZ2"," CZ3"," CH2",
" ND1"," ND2"," NE "," NE1"," NE2"," NH1"," NH2"," NZ ",
" OD1"," OD2"," OE1"," OE2"," OG "," OG1"," OH ",
" SD "," SG "
]
ATOM14 = [" N  "," CA "," C  "," O  "," CB "," CG "," CD "," CE "," NZ "," OG "," SD "," NE "," OE1"," NH1"]
AA_INT_TO_1 = "ACDEFGHIKLMNPQRSTVWYXBZJUO"
AA3 = {
"A":"ALA","C":"CYS","D":"ASP","E":"GLU","F":"PHE","G":"GLY","H":"HIS","I":"ILE","K":"LYS","L":"LEU",
"M":"MET","N":"ASN","P":"PRO","Q":"GLN","R":"ARG","S":"SER","T":"THR","V":"VAL","W":"TRP","Y":"TYR",
"B":"ASX","Z":"GLX","X":"UNK","J":"UNK","U":"SEC","O":"PYL"
}

def guess_coord_array(npz):
    candidates = []
    for k in npz.files:
        v = npz[k]
        if not hasattr(v, "shape"): 
            continue
        sh = v.shape
        if len(sh) >= 2 and sh[-1] == 3:
            dims = len(sh)
            atom_dim = sh[-2] if dims >= 3 else 1
            L = sh[0]
            score = (dims, atom_dim, L)
            candidates.append((score, k, v))
    if not candidates:
        return None, None
    candidates.sort(reverse=True, key=lambda x: x[0])
    _, key, arr = candidates[0]
    return key, arr

def guess_sequence(npz, L):
    for k in npz.files:
        v = npz[k]
        if isinstance(v, (str, bytes)):
            s = v.decode() if isinstance(v, bytes) else v
            s = re.sub(r"\s+", "", s)
            if len(s) == L:
                return s.upper()
        if hasattr(v, "dtype") and v.dtype.kind in ("U","S") and v.shape == ():
            s = re.sub(r"\s+", "", str(v))
            if len(s) == L:
                return s.upper()
    for k in npz.files:
        v = npz[k]
        if hasattr(v, "shape") and v.shape == (L,) and np.issubdtype(v.dtype, np.integer):
            ints = np.array(v, dtype=int)
            seq = "".join(AA_INT_TO_1[x] if 0 <= x < len(AA_INT_TO_1) else "X" for x in ints)
            if sum(ch != "X" for ch in seq) > 0.8 * L:
                return seq
    return "A" * L

def write_pdb(outpath, coords, seq, coord_key, src_npz):
    os.makedirs(os.path.dirname(outpath), exist_ok=True)

    if coords.ndim == 2 and coords.shape[1] == 3:
        L = coords.shape[0]
        atom_names = [" CA "]
        coords_use = coords[:, None, :]
        mode = "CA-only"
    elif coords.ndim >= 3 and coords.shape[-1] == 3:
        L = coords.shape[0]
        atoms = coords.shape[-2]
        coords_use = coords.reshape(L, atoms, 3)
        if atoms == 37:
            atom_names = ATOM37
            mode = "atom37"
        elif atoms == 14:
            atom_names = ATOM14
            mode = "atom14"
        else:
            idx = 1 if atoms > 1 else 0
            atom_names = [" CA "]
            coords_use = coords_use[:, idx:idx+1, :]
            mode = f"fallback_CA_from_atoms{atoms}"
    else:
        raise ValueError("Unsupported coordinate shape")

    if len(seq) != L:
        seq = (seq + "A"*L)[:L]

    atom_serial = 1
    with open(outpath, "w") as f:
        f.write(f"REMARK  npz2pdb source={os.path.basename(src_npz)} key={coord_key} mode={mode}\n")
        chain = "A"
        for i in range(L):
            resn = AA3.get(seq[i], "UNK")
            resi = i + 1
            for a, name in enumerate(atom_names):
                if a >= coords_use.shape[1]:
                    break
                x, y, z = coords_use[i, a]
                if not np.isfinite([x,y,z]).all():
                    continue
                f.write(
                    f"ATOM  {atom_serial:5d} {name}{resn:>4s} {chain}{resi:4d}    "
                    f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00 20.00           C\n"
                )
                atom_serial += 1
        f.write("END\n")

def convert_dir(pdir):
    npz_files = sorted(glob.glob(os.path.join(pdir, "out", "*.npz")))
    if not npz_files:
        print(f"[WARN] {pdir}: no .npz files in {pdir}/out/")
        return
    outdir = os.path.join(pdir, "pdb")
    os.makedirs(outdir, exist_ok=True)
    for npz_path in npz_files:
        base = os.path.splitext(os.path.basename(npz_path))[0]
        out_pdb = os.path.join(outdir, base + ".pdb")
        try:
            npz = np.load(npz_path, allow_pickle=True)
            coord_key, coords = guess_coord_array(npz)
            if coords is None:
                print(f"[FAIL] {npz_path}: no coordinate-like array found. keys={npz.files}")
                continue
            L = coords.shape[0]
            seq = guess_sequence(npz, L)
            write_pdb(out_pdb, coords, seq, coord_key, npz_path)
            print(f"[OK] {npz_path} -> {out_pdb} (coord_key={coord_key}, L={L})")
        except Exception as e:
            print(f"[ERROR] {npz_path}: {type(e).__name__}: {e}")

for p in ["p1","p2","p3","p4","p5","p6","p7","p8"]:
    convert_dir(p)

print("[DONE] npz->pdb conversion finished.")
PY
EOF

# -------- Final: show what to do next --------
say "Files created:"
ls -1 "$BASEDIR" | sed -n '1,50p'
echo
echo "Run job scripts:"
echo "  - $BASEDIR/run_bioemu_8.sbatch"
echo "  - $BASEDIR/convert_npz_to_pdb.sbatch"
echo
echo "Submit examples:"
echo "  sbatch --partition=<GPU_PARTITION> $BASEDIR/run_bioemu_8.sbatch"
echo "  sbatch $BASEDIR/convert_npz_to_pdb.sbatch"
echo

# Optional auto-submit
if [[ -n "$PARTITION" ]]; then
  say "Submitting BioEmu run job to partition: $PARTITION"
  sbatch --partition="$PARTITION" "$BASEDIR/run_bioemu_8.sbatch"
  echo
  echo "After the BioEmu job finishes, submit conversion:"
  echo "  sbatch $BASEDIR/convert_npz_to_pdb.sbatch"
else
  say "Auto-submit skipped (PARTITION not set)."
  echo "Find an UP GPU partition with: sinfo -o \"%P %a %D %G\" | head -n 30"
fi
