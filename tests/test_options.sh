#!/bin/bash
# shellcheck disable=SC2015
#
# Usage: bash tests/test_options.sh (in an active NanoASV environment)

# shellcheck source=tests/common.sh
source "$(dirname "${BASH_SOURCE[0]}")/common.sh"
print_header "Options"

DESCRIPTION="nanoasv is executable"
[[ -x "${NANOASV}" ]] && success "${DESCRIPTION}" || failure "${DESCRIPTION}"


## ------------------------------------------- help, version, requirements

for OPTION in -h --help ; do
    DESCRIPTION="${OPTION} prints config/help.txt"
    new_workdir
    "${NANOASV}" "${OPTION}" 2> /dev/null | \
        cmp -s - "${NANOASV_PATH}/config/help.txt" && \
        success "${DESCRIPTION}" || \
            failure "${DESCRIPTION}"

    DESCRIPTION="${OPTION} exits with status 0"
    new_workdir
    "${NANOASV}" "${OPTION}" > /dev/null 2>&1 && \
        success "${DESCRIPTION}" || \
            failure "${DESCRIPTION}"
done

for OPTION in -v --version ; do
    DESCRIPTION="${OPTION} prints the version number"
    new_workdir
    "${NANOASV}" "${OPTION}" 2> /dev/null | \
        grep -q "^NanoASV 2\.0\.0 " && \
        success "${DESCRIPTION}" || \
            failure "${DESCRIPTION}"
done

DESCRIPTION="nanoasv does not modify shell startup files"
new_workdir
"${NANOASV}" --version > /dev/null 2>&1
[[ ! -e "${HOME}/.bashrc" ]] && \
    success "${DESCRIPTION}" || \
        failure "${DESCRIPTION}"

DESCRIPTION="--requirements prints a title, then the metadata and reference requirements"
new_workdir
"${NANOASV}" --requirements 2> /dev/null | \
    cmp -s - <(printf "NanoASV file format requirements :\n\n"
               cat "${NANOASV_PATH}/config/requirements_metadata.txt" \
                   "${NANOASV_PATH}/config/requirements_reference.txt") && \
    success "${DESCRIPTION}" || \
        failure "${DESCRIPTION}"


## ------------------------------------------------ rejected command lines

DESCRIPTION="an unknown option is reported"
new_workdir
"${NANOASV}" --unknown 2>&1 > /dev/null | \
    grep -q "^Unknown option: --unknown$" && \
    success "${DESCRIPTION}" || \
        failure "${DESCRIPTION}"

DESCRIPTION="an unknown option: nothing is printed on stdout"
new_workdir
"${NANOASV}" --unknown 2> /dev/null | \
    grep -q . && \
    failure "${DESCRIPTION}" || \
        success "${DESCRIPTION}"

DESCRIPTION="an unknown option exits with status 1"
new_workdir
exits_with 1 "${NANOASV}" --unknown && \
    success "${DESCRIPTION}" || \
        failure "${DESCRIPTION}"

# help.txt documented --sam-quality by mistake: the option is --sam-qual
DESCRIPTION="--sam-quality is an unknown option"
new_workdir
"${NANOASV}" --sam-quality 10 2>&1 > /dev/null | \
    grep -q "^Unknown option: --sam-quality$" && \
    success "${DESCRIPTION}" || \
        failure "${DESCRIPTION}"

DESCRIPTION="missing -d prints config/help.txt"
new_workdir
"${NANOASV}" -o out 2>&1 > /dev/null | \
    grep -q "Synopsis" && \
    success "${DESCRIPTION}" || \
        failure "${DESCRIPTION}"

DESCRIPTION="missing -d is reported when stdin is not a terminal (cowpy)"
new_workdir
"${NANOASV}" -o out 2>&1 > /dev/null | \
    grep -q -- "-d needs an argument" && \
    success "${DESCRIPTION}" || \
        failure "${DESCRIPTION}"

DESCRIPTION="missing -d exits with status 1"
new_workdir
exits_with 1 "${NANOASV}" -o out && \
    success "${DESCRIPTION}" || \
        failure "${DESCRIPTION}"

DESCRIPTION="missing -o is reported when stdin is not a terminal (cowpy)"
new_workdir
make_input_dir input
"${NANOASV}" -d input 2>&1 > /dev/null | \
    grep -q -- "-o needs an argument" && \
    success "${DESCRIPTION}" || \
        failure "${DESCRIPTION}"

DESCRIPTION="missing -o exits with status 1"
new_workdir
make_input_dir input
exits_with 1 "${NANOASV}" -d input && \
    success "${DESCRIPTION}" || \
        failure "${DESCRIPTION}"


## --------------------------------------------------------------- dry run

DESCRIPTION="--dry-run exits with status 0"
new_workdir
"${NANOASV}" --dry-run > /dev/null 2>&1 && \
    success "${DESCRIPTION}" || \
        failure "${DESCRIPTION}"

dry_run_matches "--dry-run plans all steps up to the R script" \
                phyloseq \
                "build_phyloseq\.R "

DESCRIPTION="--dry-run keeps a -d given before it"
new_workdir
make_input_dir input
"${NANOASV}" -d input --dry-run 2>&1 | \
    rule_jobs phyloseq | \
    grep -qE "build_phyloseq\.R input " && \
    success "${DESCRIPTION}" || \
        failure "${DESCRIPTION}"

DESCRIPTION="--dry-run keeps a -o given before it"
new_workdir
"${NANOASV}" -o out --dry-run 2>&1 | \
    rule_jobs phyloseq | \
    grep -qE "build_phyloseq\.R [^ ]+ out " && \
    success "${DESCRIPTION}" || \
        failure "${DESCRIPTION}"

DESCRIPTION="--dry-run keeps a -db given before it"
new_workdir
cp "${NANOASV_PATH}/config/MOCK/mock_references/complete-reference.fasta" \
   my_reference.fasta
"${NANOASV}" -db my_reference.fasta --dry-run 2>&1 | \
    rule_jobs database_indexing | \
    grep -qE "my_reference\.mmi " && \
    success "${DESCRIPTION}" || \
        failure "${DESCRIPTION}"


## --------------------------------------------------------- default values

dry_run_matches "default chopper parameters: -q 8 -l 1300 --maxlength 1700" \
                sequence_quality_filtering \
                "chopper -q 8 -l 1300 --maxlength 1700 "

dry_run_matches "default subsampling: 50,000 reads (200,000 lines)" \
                subsampling \
                "head -n 200000 "

dry_run_matches "default samtools mapping quality: 0" \
                sam_to_bam_format \
                "samtools view .* -q 0 "

dry_run_matches "default minimap2 model: map-ont" \
                minimap2 \
                "minimap2 -a -x map-ont "

dry_run_matches "default FastTree model: fastest" \
                build_tree \
                "FastTree -nt -fastest "

dry_run_matches "default vsearch identity: 0.7" \
                vsearch \
                "--id 0\.7 "

dry_run_matches "default minimum cluster abundance: 5" \
                vsearch \
                "--minsize 5 "

dry_run_matches "default number of threads: 1" \
                vsearch \
                "--threads 1 "

# mafft asks for 20 threads: Snakemake gives it at most --cores
dry_run_matches "default number of cores: 1 (mafft gets 1 thread)" \
                align_sequences \
                "mafft --thread 1 "

dry_run_matches "default R cleaning and tree: on (1 1)" \
                phyloseq \
                "build_phyloseq\.R [^ ]+ [^ ]+ 1 1 "


## ------------------------------------------------------ option wiring

for OPTION in -q --quality ; do
    dry_run_matches "${OPTION} is passed to chopper -q" \
                    sequence_quality_filtering \
                    "chopper -q 12 " "${OPTION}" 12
done

for OPTION in -l --minlength ; do
    dry_run_matches "${OPTION} is passed to chopper -l" \
                    sequence_quality_filtering \
                    "chopper -q 8 -l 1000 " "${OPTION}" 1000
done

for OPTION in -L --maxlength ; do
    dry_run_matches "${OPTION} is passed to chopper --maxlength" \
                    sequence_quality_filtering \
                    "--maxlength 2000 " "${OPTION}" 2000
done

dry_run_matches "--subsampling is converted to fastq lines (x 4)" \
                subsampling \
                "head -n 40 " --subsampling 10

for VALUE in abc 0 -5 1.5 ; do
    DESCRIPTION="--subsampling ${VALUE} is rejected"
    new_workdir
    "${NANOASV}" --dry-run --subsampling "${VALUE}" 2>&1 > /dev/null | \
        grep -q "^ERROR: --subsampling must be a positive integer" && \
        success "${DESCRIPTION}" || \
            failure "${DESCRIPTION}"

    DESCRIPTION="--subsampling ${VALUE} exits with status 1"
    new_workdir
    exits_with 1 "${NANOASV}" --dry-run --subsampling "${VALUE}" && \
        success "${DESCRIPTION}" || \
            failure "${DESCRIPTION}"
done

dry_run_matches "--sam-qual is passed to samtools view -q" \
                sam_to_bam_format \
                "samtools view .* -q 7 " --sam-qual 7

dry_run_matches "--model is passed to minimap2 -x" \
                minimap2 \
                "minimap2 -a -x asm5 " --model asm5

dry_run_matches "--fasttree-model is passed to FastTree" \
                build_tree \
                "FastTree -nt -gtr " --fasttree-model gtr

for OPTION in -i --id-vsearch ; do
    dry_run_matches "${OPTION} is passed to vsearch --id" \
                    vsearch \
                    "--id 0\.9 " "${OPTION}" 0.9
done

for OPTION in -ab --minab ; do
    dry_run_matches "${OPTION} is passed to vsearch --minsize" \
                    vsearch \
                    "--minsize 7 " "${OPTION}" 7
done

for OPTION in -p --num-process ; do
    dry_run_matches "${OPTION} is passed to vsearch --threads" \
                    vsearch \
                    "--threads 3 " "${OPTION}" 3
    dry_run_matches "${OPTION} is passed to chopper --threads" \
                    sequence_quality_filtering \
                    "chopper .* --threads 3 " "${OPTION}" 3
    dry_run_matches "${OPTION} is passed to porechop_abi --threads" \
                    adapters_trimming \
                    "porechop_abi .* --threads 3 " "${OPTION}" 3
    dry_run_matches "${OPTION} is passed to minimap2 -t (indexing)" \
                    database_indexing \
                    "minimap2 -x map-ont -t 3 -d " "${OPTION}" 3
    dry_run_matches "${OPTION} is passed to minimap2 -t (mapping)" \
                    minimap2 \
                    "minimap2 -a -x map-ont -t 3 " "${OPTION}" 3
    dry_run_matches "${OPTION} sets the number of cores (mafft gets 3 threads)" \
                    align_sequences \
                    "mafft --thread 3 " "${OPTION}" 3
done

dry_run_matches "--no-r-cleaning is passed to the R script" \
                phyloseq \
                "build_phyloseq\.R [^ ]+ [^ ]+ 0 1 " --no-r-cleaning

dry_run_matches "--notree is passed to the R script" \
                phyloseq \
                "build_phyloseq\.R [^ ]+ [^ ]+ 1 0 " --notree

DESCRIPTION="a tree is built by default"
new_workdir
"${NANOASV}" --dry-run 2>&1 | \
    grep -q "^rule build_tree:$" && \
    success "${DESCRIPTION}" || \
        failure "${DESCRIPTION}"

DESCRIPTION="--notree skips the phylogeny"
new_workdir
"${NANOASV}" --dry-run --notree > dry_run.txt 2>&1
grep -q "^rule phyloseq:$" dry_run.txt && \
    ! grep -qE "^rule (tree_reference_sequences|tree_input_sequences|align_sequences|build_tree):$" dry_run.txt && \
    success "${DESCRIPTION}" || \
        failure "${DESCRIPTION}"

for OPTION in -d --dir ; do
    make_input_dir "${TMP_ROOT}/input_${OPTION}"
    dry_run_matches "${OPTION} is passed to the R script" \
                    phyloseq \
                    "build_phyloseq\.R ${TMP_ROOT}/input_${OPTION} " \
                    "${OPTION}" "${TMP_ROOT}/input_${OPTION}"
done

for OPTION in -o --out ; do
    dry_run_matches "${OPTION} is passed to the R script" \
                    phyloseq \
                    "build_phyloseq\.R [^ ]+ ${TMP_ROOT}/out " \
                    "${OPTION}" "${TMP_ROOT}/out"
done

for OPTION in -db --database ; do
    cp "${NANOASV_PATH}/config/MOCK/mock_references/complete-reference.fasta" \
       "${TMP_ROOT}/my_reference.fasta"
    dry_run_matches "${OPTION} is indexed by minimap2" \
                    database_indexing \
                    "my_reference\.mmi ${TMP_ROOT}/my_reference\.fasta" \
                    "${OPTION}" "${TMP_ROOT}/my_reference.fasta"
done

mkdir "${TMP_ROOT}/metadata"
cp "${NANOASV_PATH}/config/MOCK/metadata.csv" "${TMP_ROOT}/metadata/"
dry_run_matches "--metadata is passed to the R script" \
                phyloseq \
                "build_phyloseq\.R .* ${TMP_ROOT}/metadata( |$)" \
                --metadata "${TMP_ROOT}/metadata"

dry_run_matches "--mock sets the number of threads to 2" \
                vsearch \
                "--threads 2 " --mock



## ------------------------------------------------------ snakemake options

# a stand-in snakemake that prints its arguments, one per line
readonly FAKE_SNAKEMAKE_DIR="${TMP_ROOT}/fake_snakemake"
mkdir -p "${FAKE_SNAKEMAKE_DIR}"
printf '#!/bin/bash\nprintf "%%s\\n" "$@"\n' > "${FAKE_SNAKEMAKE_DIR}/snakemake"
chmod +x "${FAKE_SNAKEMAKE_DIR}/snakemake"

for OPTION in --rerun-incomplete --unlock ; do
    DESCRIPTION="${OPTION} is passed to snakemake"
    new_workdir
    PATH="${FAKE_SNAKEMAKE_DIR}:${PATH}" "${NANOASV}" --dry-run "${OPTION}" 2> /dev/null | \
        grep -qx -- "${OPTION}" && \
        success "${DESCRIPTION}" || \
            failure "${DESCRIPTION}"
done

DESCRIPTION="no empty argument is passed to snakemake"
new_workdir
PATH="${FAKE_SNAKEMAKE_DIR}:${PATH}" "${NANOASV}" --dry-run > arguments.txt 2> /dev/null
grep -qx -- "--config" arguments.txt && \
    ! grep -qx "" arguments.txt && \
    success "${DESCRIPTION}" || \
        failure "${DESCRIPTION}"

DESCRIPTION="-d, -o and -db with spaces: the dry run plans all steps"
new_workdir
make_input_dir "my input"
cp "${NANOASV_PATH}/config/MOCK/mock_references/complete-reference.fasta" \
   "my reference.fasta"
"${NANOASV}" --dry-run -d "my input" -o "my output" -db "my reference.fasta" 2>&1 | \
    rule_jobs phyloseq | \
    grep -q "build_phyloseq\.R 'my input' 'my output' " && \
    success "${DESCRIPTION}" || \
        failure "${DESCRIPTION}"

## -------------------------------------------------------- tmp_files/

DESCRIPTION="tmp_files/ is kept by default"
new_workdir
"${NANOASV}" --dry-run > /dev/null 2>&1
[[ -d tmp_files ]] && \
    success "${DESCRIPTION}" || \
        failure "${DESCRIPTION}"

for OPTION in --remove-tmp --mock ; do
    DESCRIPTION="${OPTION} removes tmp_files/"
    new_workdir
    "${NANOASV}" --dry-run "${OPTION}" > /dev/null 2>&1
    [[ ! -e tmp_files ]] && \
        success "${DESCRIPTION}" || \
            failure "${DESCRIPTION}"
done

exit_with_failure_count
