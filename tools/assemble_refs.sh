#!/bin/bash
# Assemble the runtime reference directories after the NFS builds finish.
#   ref/     : human hg38 + GENCODE49 reference
#   ref_hiv/ : same, with HIV-1 (HXB2) transcripts added to the transcriptome
set -euo pipefail
J=/home/dclavijo/my_code/hiv_research/JAFFA-version-2.5
B=/media/nfs_op/backup/dclavijo/jaffa_ref_build

# ---------- ref/ : human reference ----------
R=$J/ref
mkdir -p "$R"
cp -f "$B/hg38.fa" "$R/"
cp -f "$B/hg38_gencode49.fa" "$B/hg38_gencode49.tab" "$B/hg38_gencode49.bed" "$R/"
cp -f "$B"/hg38_gencode49.?.bt2 "$B"/hg38_gencode49.rev.?.bt2 "$R/"
cp -f "$B"/Masked_hg38.?.bt2 "$B"/Masked_hg38.rev.?.bt2 "$R/"
cp -f "$B"/hg38_gencode49_blast.* "$R/"
echo "ref/ assembled:"
ls "$R" | wc -l

# ---------- ref_hiv/ : HIV-aware reference ----------
H=$J/ref_hiv
mkdir -p "$H"
cd "$H"
ln -sfn "$R/hg38.fa" hg38.fa
ln -sfn "$R/hg38_gencode49.bed" hg38_gencode49.bed
for f in "$R"/Masked_hg38.?.bt2 "$R"/Masked_hg38.rev.?.bt2; do
    ln -sfn "$f" "$(basename "$f")"
done
ln -sfn "$B/hg38_gencode49_hiv.fa" hg38_gencode49.fa
ln -sfn "$B/hg38_gencode49_hiv.tab" hg38_gencode49.tab
for f in "$B"/hg38_gencode49_hiv.?.bt2 "$B"/hg38_gencode49_hiv.rev.?.bt2; do
    ln -sfn "$f" "$(basename "${f/_hiv/}")"
done
for f in "$B"/hg38_gencode49_hiv_blast.*; do
    ln -sfn "$f" "$(basename "${f/_hiv_blast/_blast}")"
done
echo "ref_hiv/ assembled:"
ls -l "$H" | awk '{print $9, $10, $11}' | column -t | head -40
echo REF_DIRS_READY
