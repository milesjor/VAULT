#!/bin/bash
# Chongwei 20181011
# Email: chongwei.bi@kaust.edu.sa
set -eo pipefail

if [[ $# -lt 1 ]]; then
    echo "ERROR! This script is a part of VAULT, not intended for sole usage. See commands with 'vault -h'"
    exit 1
fi

#==========================#
#= get required arguments =#
#==========================#

n=""           # name
s=""           # save path
l=""           # UMIs left flank
u=""           # UMIs: NNNNNNNN
r=""           # UMIs right flank
input=""       # Direction to fastq
error=""
umi_end=""
para=""        # parameter for umi adapter extraction
thread="0"

while getopts ":n:q:l:u:r:s:e:t:35" option;
do
    case ${option} in
        n)
            n=$OPTARG
        ;;
        q)
            input=$OPTARG
        ;;
        l)
            l=$OPTARG
        ;;
        u)
            u=$OPTARG
        ;;
        r)
            r=$OPTARG
        ;;
        s)
            s=$OPTARG
        ;;
        e)
            error=$OPTARG
        ;;
        t)
            thread=$OPTARG
        ;;
        3)
            umi_end="3"
            para="a"
        ;;
        5)
            umi_end="5"
            para="g"
        ;;
        ?)
            echo "Invalid option: -$OPTARG" >&2
            exit 1
        ;;
        :)
            echo "Option -$OPTARG requires an argument." >&2
            exit 1
        ;;
    esac
done

if [[ -z "$s" || -z "$n" || -z "$umi_end" || -z "$input" || -z "$u" || -z "$l" || -z "$r" ]]; then
    echo "Missing UMI extraction argument" >&2
    exit 1
fi
mkdir -p "$s/$n"
s="$s/$n/${umi_end}end_UMIs"
mkdir "$s"
base="$s/$n"
log="$base.00.cut_adapter.summary"
trap 'echo "UMI extraction failed at line $LINENO; see $log" >&2' ERR
cutadapt_bin="${VAULT_CUTADAPT_BIN:-cutadapt}"

rc() {
    printf '%s\n' "$1" | tr 'ATGCBDHKMRSVWY' 'TACGVHDMKYSBWR' | rev
}
l=$(printf '%s' "$l" | tr 'a-z' 'A-Z')
u=$(printf '%s' "$u" | tr 'a-z' 'A-Z')
r=$(printf '%s' "$r" | tr 'a-z' 'A-Z')
umi="$l$u$r"
if [[ "$umi_end" == 3 ]]; then
    umi=$(rc "$umi")
    left=$(rc "$r")
    r=$(rc "$l")
    l="$left"
fi
length=${#u}
echo "Extracting $umi_end end adapter $umi (UMI length $length)" > "$log"

# Stream the detail table on stdout to avoid storing a copy of every raw read.
# Descriptions can contain tabs, so locate the named adapter from the right.
"$cutadapt_bin" -e "$error" --overlap 3 -j "$thread" "-$para" "Whole_UMIs_Adapter=$umi" \
    --action=lowercase --discard-untrimmed -o /dev/null "$input" \
    --quiet --info-file=- 2>> "$log" |
awk -F "\t" -v summary_file="$log" -v min_span="$length" -v qual_file="$base.02.match.tsv" '
{
    for (i = NF; i >= 8; i--) {
        if ($i == "Whole_UMIs_Adapter" && $(i-6) ~ /^[0-9]+$/ && $(i-5) ~ /^[0-9]+$/ && $(i-4) ~ /^[0-9]+$/) {
            if (length($(i-2)) < min_span) break
            if (i+2 > NF || length($(i+2)) != length($(i-2))) {
                print "Missing or invalid Cutadapt match quality" > "/dev/stderr"
                exit 1
            }
            read_id = $1
            sub(/[[:space:]].*$/, "", read_id)
            print read_id "\t" $(i-5) "\t" $(i+2) > qual_file
            print ">" read_id
            print toupper($(i-2))
            matched++
            break
        }
    }
}
END {print "Reads inspected: " NR "; matched: " (matched+0) >> summary_file}
' > "$base.02.extracted.UMI_adapter.fasta"

# One end may legitimately have no matches. Avoid feeding an empty file to cutadapt.
if [[ -s "$base.02.extracted.UMI_adapter.fasta" ]]; then
    "$cutadapt_bin" -e "$error" -j "$thread" -g "left_flank=$l" --action=lowercase \
        --discard-untrimmed -o "$base.03.adapter_with_left_flank.fasta" \
        "$base.02.extracted.UMI_adapter.fasta" --info-file="$base.03.cut_left_flank.detail" >> "$log" 2>&1
    awk -F "\t" 'NF>=8 && $8=="left_flank" {print ">"$1"\n"$7}' \
        "$base.03.cut_left_flank.detail" > "$base.04.adapter_without_left_flank.fasta"
fi

if [[ -s "$base.04.adapter_without_left_flank.fasta" ]]; then
    "$cutadapt_bin" -e "$error" -j "$thread" -a "right_flank=${r}X" --action=lowercase \
        --discard-untrimmed -o "$base.05.adapter_with_right_flank.fasta" \
        "$base.04.adapter_without_left_flank.fasta" --info-file="$base.05.cut_right_flank.detail" >> "$log" 2>&1
    "$cutadapt_bin" -e "$error" -j "$thread" -a "right_flank=${r}X" --action=trim \
        --discard-untrimmed -o "$base.05.adapter_without_right_flank.fasta" \
        "$base.04.adapter_without_left_flank.fasta" >> "$log" 2>&1
else
    : > "$base.05.cut_right_flank.detail"
    : > "$base.05.adapter_with_right_flank.fasta"
    : > "$base.05.adapter_without_right_flank.fasta"
fi

# Historical .csv suffix; fields are separated by a tab, not commas.
awk -v expected_length="$length" '
/^>/ {
    read_id = substr($0, 2)
    sub(/[[:space:]].*$/, "", read_id)
    next
}
length($0) == expected_length {print toupper($0) "\t" read_id}
' "$base.05.adapter_without_right_flank.fasta" > "$base.06.1umi.2read_name.csv"
