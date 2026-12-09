#!/bin/bash
# shellcheck disable=SC2015
#
# Usage: bash tests/test_mini_run.sh (in an active NanoASV environment)
#
# Full runs on the dataset made by make_mini_dataset.py, where the fate
# of each read is known. Set NORMALIZED_MINI_RESULTS to a directory to
# keep the normalized results of the default run (golden files).

# shellcheck source=tests/common.sh
source "$(dirname "${BASH_SOURCE[0]}")/common.sh"
print_header "Mini run"

TESTS_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
readonly TESTS_DIR
readonly DATASET="${TMP_ROOT}/mini"
readonly NORMALIZED="${NORMALIZED_MINI_RESULTS:-${TMP_ROOT}/normalized_mini}"

python3 -I "${TESTS_DIR}/make_mini_dataset.py" "${DATASET}"

# usage: mini_run INPUT_DIR OUTPUT_DIR [OPTION...]
mini_run () {
    local -r input_dir="${1}"
    local -r output_dir="${2}"
    shift 2
    "${NANOASV}" -d "${input_dir}" -o "${output_dir}" \
                 -db "${DATASET}/reference.fasta" "$@" > /dev/null 2>&1
}


## ------------------------------------------------------------ default run

DESCRIPTION="default run exits with status 0"
new_workdir
mini_run "${DATASET}" out && \
    success "${DESCRIPTION}" || \
        failure "${DESCRIPTION}"
RESULTS="${PWD}/out/Results"

DESCRIPTION="default run: normalized results match tests/golden/mini"
bash "${TESTS_DIR}/normalize_results.sh" "${RESULTS}" "${NORMALIZED}"
diff -r "${TESTS_DIR}/golden/mini" "${NORMALIZED}" && \
    success "${DESCRIPTION}" || \
        failure "${DESCRIPTION}"

DESCRIPTION="tool messages are kept in tmp_files/logs/ (minimap2)"
[[ -s tmp_files/logs/minimap2/barcode01.log ]] && \
    success "${DESCRIPTION}" || \
        failure "${DESCRIPTION}"

DESCRIPTION="the R step output is kept in tmp_files/logs/"
grep -q "Exporting results" tmp_files/logs/phyloseq.log && \
    success "${DESCRIPTION}" || \
        failure "${DESCRIPTION}"

DESCRIPTION="read counts: subsampled = unmapped + low_mapq + assigned, for each sample"
awk -F "\t" 'NR > 1 && $5 != $6 + $7 + $8 { bad = 1 } END { exit NR > 1 && ! bad ? 0 : 1 }' \
    "${RESULTS}/Read_counts.tsv" && \
    success "${DESCRIPTION}" || \
        failure "${DESCRIPTION}"

DESCRIPTION="issue #154 --- reverse-strand reads are kept"
grep -qx "2 REV1\.1\.1500" "${RESULTS}/ASV/barcode01_abundance.tsv" && \
    success "${DESCRIPTION}" || \
        failure "${DESCRIPTION}"

# AB1.1.15 is a prefix of AB1.1.1500
for BARCODE in barcode01 barcode02 ; do
    DESCRIPTION="taxonomy of ${BARCODE}: exactly the references with reads"
    cmp -s <(cut -d " " -f 2 "${RESULTS}/ASV/${BARCODE}_abundance.tsv" | sort) \
           <(cut -d " " -f 1 "${RESULTS}/Tax/Taxonomy_${BARCODE}.csv" | sort) && \
        success "${DESCRIPTION}" || \
            failure "${DESCRIPTION}"
done

DESCRIPTION="5 identical unmatched reads form one unknown cluster"
tail -n +2 "${NORMALIZED}/Unknown_clusters/unknown_clusters.tsv" | \
    cmp -s - <(printf "UUID_Unknown_cluster_1\t5\n") && \
    success "${DESCRIPTION}" || \
        failure "${DESCRIPTION}"

DESCRIPTION="R cleaning removes Eukaryota, Mitochondria and Chloroplast"
grep -qE '^"(EUK|MITO|CHLO)\.' "${RESULTS}/CSV/Taxonomy-Abundance_table.csv" && \
    failure "${DESCRIPTION}" || \
        success "${DESCRIPTION}"

DESCRIPTION="R cleaning keeps taxa with missing ranks"
grep -q '^"SHORT\.1\.1500",' "${RESULTS}/CSV/Taxonomy-Abundance_table.csv" && \
    success "${DESCRIPTION}" || \
        failure "${DESCRIPTION}"

DESCRIPTION="R cleaning keeps a reference without taxonomy (ID only)"
new_workdir
sed 's/^>AB1\.1\.1500 .*/>AB1.1.1500/' "${DATASET}/reference.fasta" > id_only.fasta
mini_run "${DATASET}" out -db id_only.fasta
grep -q '^"AB1\.1\.1500",' out/Results/CSV/Taxonomy-Abundance_table.csv && \
    success "${DESCRIPTION}" || \
        failure "${DESCRIPTION}"


## ------------------------------------------------------- --no-r-cleaning

DESCRIPTION="--no-r-cleaning keeps Eukaryota, Mitochondria and Chloroplast"
new_workdir
mini_run "${DATASET}" out --no-r-cleaning
grep -cE '^"(EUK|MITO|CHLO)\.' out/Results/CSV/Taxonomy-Abundance_table.csv | \
    grep -qx "3" && \
    success "${DESCRIPTION}" || \
        failure "${DESCRIPTION}"



## ------------------------------------------------ SILVA 144 layout

# usage: add_kingdom_rank KINGDOM < REFERENCE > REFERENCE
# SILVA 144 layout: a kingdom rank after the domain, eight ranks for
# prokaryotes
add_kingdom_rank () {
    awk -v kingdom="${1}" '
        /^>/ && $2 ~ /^Bacteria;/ {
            id = $1
            ranks = substr($0, length(id) + 2)
            n = split(ranks, rank, ";")
            out = rank[1] ";" kingdom
            for (i = 2; i <= n; i++) out = out ";" rank[i]
            for (i = n + 2; i <= 8; i++) out = out ";Incertae Sedis"
            print id " " out
            next
        }
        {print}'
}

DESCRIPTION="SILVA 144 layout: ranks are named Domain, Kingdom, Phylum... Species"
new_workdir
add_kingdom_rank "Pseudomonadati" < "${DATASET}/reference.fasta" > silva144.fasta
mini_run "${DATASET}" out -db silva144.fasta
head -n 1 out/Results/CSV/Taxonomy-Abundance_table.csv | \
    grep -qx '"","Domain","Kingdom","Phylum","Class","Order","Family","Genus","Species","barcode01","barcode02"' && \
    success "${DESCRIPTION}" || \
        failure "${DESCRIPTION}"

DESCRIPTION="SILVA 144 layout: the kingdom rank is kept"
grep -q '^"AB1\.1\.1500","Bacteria","Pseudomonadati","Proteobacteria",' \
     out/Results/CSV/Taxonomy-Abundance_table.csv && \
    success "${DESCRIPTION}" || \
        failure "${DESCRIPTION}"

DESCRIPTION="SILVA 144 layout: R cleaning removes Eukaryota, Mitochondria and Chloroplast"
[[ -s out/Results/CSV/Taxonomy-Abundance_table.csv ]] && \
    ! grep -qE '^"(EUK|MITO|CHLO)\.' out/Results/CSV/Taxonomy-Abundance_table.csv && \
    success "${DESCRIPTION}" || \
        failure "${DESCRIPTION}"

DESCRIPTION="eight ranks without a SILVA 144 kingdom (-ati): default rank names"
new_workdir
add_kingdom_rank "Unclassified" < "${DATASET}/reference.fasta" > eight_ranks.fasta
mini_run "${DATASET}" out -db eight_ranks.fasta
head -n 1 out/Results/CSV/Taxonomy-Abundance_table.csv | \
    grep -q '^"","Kingdom","Phylum",' && \
    success "${DESCRIPTION}" || \
        failure "${DESCRIPTION}"


## ------------------------------------------------- paths with spaces

DESCRIPTION="-d, -o and -db with spaces: normalized results match tests/golden/mini"
new_workdir
cp -r "${DATASET}" "my input"
mv "my input/reference.fasta" "my reference.fasta"
"${NANOASV}" -d "my input" -o "my output" -db "my reference.fasta" > /dev/null 2>&1 && \
    bash "${TESTS_DIR}/normalize_results.sh" "my output/Results" "my normalized results" && \
    diff -r "${TESTS_DIR}/golden/mini" "my normalized results" && \
    success "${DESCRIPTION}" || \
        failure "${DESCRIPTION}"


## ------------------------------------------------- reads below --sam-qual

DESCRIPTION="issue #145 --- reads below --sam-qual are counted as low_mapq"
new_workdir
mini_run "${DATASET}" out --sam-qual 61
printf "barcode01\t9\t0\nbarcode02\t4\t0\n" | \
    cmp -s - <(cut -f 1,7,8 out/Results/Read_counts.tsv | tail -n +2) && \
    success "${DESCRIPTION}" || \
        failure "${DESCRIPTION}"

## ------------------------------------------------ exact ID matching

DESCRIPTION="the tree has no tip for a reference without reads (AB1.1.15 is a prefix of AB1.1.1500)"
new_workdir
cp -r "${DATASET}" input
rm -r input/barcode02
sed -i "/^barcode02,/d" input/metadata.csv
mini_run input out && \
    ! grep -qF "AB1.1.1500" out/Results/Phylogeny/ASV.tree && \
    success "${DESCRIPTION}" || \
        failure "${DESCRIPTION}"


## ---------------------------------------- leftovers from an earlier run

# same working directory: run 2 drops barcode02, which holds the unknown
# reads and the only read of AB1.1.1500
new_workdir
cp -r "${DATASET}" without_barcode02
rm -r without_barcode02/barcode02
sed -i "/^barcode02,/d" without_barcode02/metadata.csv
mini_run "${DATASET}" out1

DESCRIPTION="a run after an earlier run in the same directory exits with status 0"
mini_run without_barcode02 out2 && \
    success "${DESCRIPTION}" || \
        failure "${DESCRIPTION}"

DESCRIPTION="results have no sample from an earlier run"
[[ -e out2/Results/ASV/barcode01_abundance.tsv ]] && \
    ! compgen -G "out2/Results/*/*barcode02*" > /dev/null && \
    success "${DESCRIPTION}" || \
        failure "${DESCRIPTION}"

DESCRIPTION="the tree has no reference from an earlier run"
[[ -s out2/Results/Phylogeny/ASV.tree ]] && \
    ! grep -qF "AB1.1.1500" out2/Results/Phylogeny/ASV.tree && \
    success "${DESCRIPTION}" || \
        failure "${DESCRIPTION}"

DESCRIPTION="results have no unknown clusters from an earlier run"
[[ -d out2/Results/Unknown_clusters ]] && \
    ! compgen -G "out2/Results/Unknown_clusters/*" > /dev/null && \
    success "${DESCRIPTION}" || \
        failure "${DESCRIPTION}"


## ------------------------------------------------ sample names

DESCRIPTION="a sample name with an underscore (soil_A) is kept"
new_workdir
cp -r "${DATASET}" input
mv input/barcode02 input/soil_A
sed -i "s/^barcode02,/soil_A,/" input/metadata.csv
mini_run input out && \
    head -n 1 out/Results/CSV/Taxonomy-Abundance_table.csv | \
    grep -q '"barcode01","soil_A"$' && \
    success "${DESCRIPTION}" || \
        failure "${DESCRIPTION}"

new_workdir
cp -r "${DATASET}" input
mv input/barcode02 input/2soil-A
sed -i "s/^barcode02,/2soil-A,/" input/metadata.csv
mini_run input out

DESCRIPTION="a sample name with a leading digit and a dash is kept in the CSV header"
head -n 1 out/Results/CSV/Taxonomy-Abundance_table.csv | \
    grep -q '"2soil-A","barcode01"$' && \
    success "${DESCRIPTION}" || \
        failure "${DESCRIPTION}"

DESCRIPTION="a sample name with a leading digit and a dash keeps its unknown-cluster reads"
grep -q '^"UUID_Unknown_cluster_1",.*,5,0$' \
     <(sed -E 's/[0-9a-f-]{36}_Unknown_cluster_/UUID_Unknown_cluster_/' out/Results/CSV/Taxonomy-Abundance_table.csv) && \
    success "${DESCRIPTION}" || \
        failure "${DESCRIPTION}"

DESCRIPTION="unmatched reads of a sample not named barcode* are clustered"
new_workdir
cp -r "${DATASET}" input
mv input/barcode02 input/soilA
sed -i "s/^barcode02,/soilA,/" input/metadata.csv
mini_run input out
head -n 1 out/Results/Unknown_clusters/unknown_clusters.tsv | \
    cut -f 2 | \
    grep -qx "soilA" && \
    success "${DESCRIPTION}" || \
        failure "${DESCRIPTION}"

DESCRIPTION="input without any barcode* directory: samples are kept in the CSV header"
new_workdir
cp -r "${DATASET}" input
mv input/barcode01 input/2soil
mv input/barcode02 input/soil-A
sed -i -e "s/^barcode01,/2soil,/" -e "s/^barcode02,/soil-A,/" input/metadata.csv
mini_run input out && \
    head -n 1 out/Results/CSV/Taxonomy-Abundance_table.csv | \
    grep -q '"2soil","soil-A"$' && \
    success "${DESCRIPTION}" || \
        failure "${DESCRIPTION}"

DESCRIPTION="unknown clusters get a lowercase uuid, whatever the system's uuidgen (uppercase on macOS)"
new_workdir
mkdir fake_bin
printf '#!/bin/sh\necho 663408A2-617D-428C-A76E-97B279D0AFCD\n' > fake_bin/uuidgen
chmod +x fake_bin/uuidgen
PATH="${PWD}/fake_bin:${PATH}" mini_run "${DATASET}" out
tail -n +2 out/Results/Unknown_clusters/unknown_clusters.tsv | \
    grep -qxE '[0-9a-f]{8}(-[0-9a-f]{4}){3}-[0-9a-f]{12}_Unknown_cluster_1[[:blank:]]5' && \
    success "${DESCRIPTION}" || \
        failure "${DESCRIPTION}"

exit_with_failure_count
