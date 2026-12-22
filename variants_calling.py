import subprocess
import sys
import logging
import os
import shlex

"""
bcftools mpileup options
-A, --count-orphans
Do not skip anomalous read pairs in variant calling.
-q, -min-MQ INT
Minimum mapping quality for an alignment to be used [0]
-Q, --min-BQ INT
Minimum base quality for a base to be considered [13]
-x, --ignore-overlaps
Disable read-pair overlap detection.
"""


def finalize_snv_vcf(vcf_file, variant_id=None):
    """Fix bcftools INFO/MQ type and optionally set variant IDs."""
    if not os.path.isfile(vcf_file):
        raise FileNotFoundError(vcf_file)

    tmp_file = vcf_file + ".tmp"

    with open(vcf_file, "r") as infile, open(tmp_file, "w") as outfile:
        for line in infile:
            if (
                line.startswith("##INFO=<ID=MQ,")
                and "Type=Integer" in line
            ):
                line = line.replace("Type=Integer", "Type=Float", 1)

            elif variant_id and not line.startswith("#"):
                fields = line.rstrip("\n").split("\t")
                if len(fields) >= 3:
                    fields[2] = variant_id
                    line = "\t".join(fields) + "\n"

            outfile.write(line)

    os.replace(tmp_file, vcf_file)


def run_logged_command(cmd, save):
    try:
        result = subprocess.run(
            ['bash', '-eo', 'pipefail', '-c', cmd],
            check=True,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            universal_newlines=True,
        )
    except subprocess.CalledProcessError as e:
        if e.stdout:
            logging.error("stdout from " + save + " :\n" + e.stdout)
        if e.stderr:
            logging.error("stderr from " + save + " :\n" + e.stderr)
        logging.error(
            "Command failed in %s with exit code %s",
            save,
            e.returncode,
        )
        raise

    if result.stdout:
        logging.info("stdout from " + save + " :\n" + result.stdout)
    if result.stderr:
        logging.info("stderr from " + save + " :\n" + result.stderr)

    return result


def snv_calling(save, thread, ax, refer, fastq, name):
    count_number = """awk 'BEGIN{n=0}{if($3>=3)n+=1}END{print n}' """
    raw_vcf = os.path.join(save, "vcf", name + ".snv.raw.vcf")
    final_vcf = os.path.join(save, "vcf", name + ".snv.vcf")

    sam_q = shlex.quote(os.path.join(save, name + ".sv.sam"))
    bam_q = shlex.quote(os.path.join(save, name + ".sv.sorted.bam"))
    log_q = shlex.quote(os.path.join(save, name + "_alignment_summary.log"))
    cov_q = shlex.quote(os.path.join(save, name + ".coverage.txt"))
    cov3_q = shlex.quote(os.path.join(save, name + ".coverage.3plus.txt"))
    raw_vcf_q = shlex.quote(raw_vcf)
    final_vcf_q = shlex.quote(final_vcf)
    refer_q = shlex.quote(refer)
    ax_q = shlex.quote(str(ax))
    name_q = shlex.quote(str(name))
    if isinstance(fastq, (tuple, list)):
        fastq_q = " ".join(shlex.quote(str(p)) for p in fastq)
    elif os.path.exists(str(fastq)):
        fastq_q = shlex.quote(str(fastq))
    else:
        fastq_q = " ".join(shlex.quote(p) for p in shlex.split(str(fastq)))

    align_cmd = """# alignment
             minimap2 -t {thread} -a -x {ax} -Y --MD {refer} {fastq} > {sam} 2>>{log}
             echo "====== Alignment summary ======" >> {log}
             awk '!/^@/' {sam} | cut -f 3 | sort | uniq -c | sort -n >> {log}
             echo "===============================" >> {log}
             samtools sort -@ {thread} {sam} -o {bam} >> {log}
             samtools index -@ {thread} {bam}
             """.format(thread=thread,
                        ax=ax_q,
                        refer=refer_q,
                        fastq=fastq_q,
                        sam=sam_q,
                        bam=bam_q,
                        log=log_q)

    call_cmd = """# SNV calling
             bcftools mpileup --threads {thread} -Q 10 -Ou -A -f {refer} {bam} 2>>{log} | \
             bcftools call --threads {thread} -Ov -mv 2>>{log} > {raw_vcf}
             """.format(thread=thread,
                        refer=refer_q,
                        bam=bam_q,
                        log=log_q,
                        raw_vcf=raw_vcf_q)

    norm_cmd = """# SNV normalization
             bcftools norm --threads {thread} -Ov -f {refer} {raw_vcf} 2>>{log} > {final_vcf}
             samtools depth -d 0 {bam} > {cov}
             cat {cov} | {count_number} | xargs echo {name} > {cov3}
             """.format(thread=thread,
                        refer=refer_q,
                        bam=bam_q,
                        log=log_q,
                        cov=cov_q,
                        cov3=cov3_q,
                        name=name_q,
                        raw_vcf=raw_vcf_q,
                        final_vcf=final_vcf_q,
                        count_number=count_number)

    for cmd in (align_cmd, call_cmd):
        run_logged_command(cmd, save)

    finalize_snv_vcf(raw_vcf)

    run_logged_command(norm_cmd, save)
    finalize_snv_vcf(final_vcf, name)


def sv_calling(
    save,
    thread,
    refer,
    fastq,
    name,
    map_mode='-x ont',
    sv_caller='sniffles1',
    sniffles_bin='sniffles',
    min_support=3,
):
    bam = shlex.quote(os.path.join(save, name + ".sv.sorted.bam"))
    vcf = shlex.quote(os.path.join(save, "vcf", name + ".sv.vcf"))
    log = shlex.quote(os.path.join(save, name + "_alignment_summary.log"))
    sniffles_cmd = shlex.quote(str(sniffles_bin or "sniffles"))

    if sv_caller == "sniffles2":
        call_cmd = (
            f"{sniffles_cmd} --input {bam} "
            f"--vcf {vcf} "
            f"--threads {thread} "
            f"--minsupport {min_support} >> {log} 2>&1"
        )
    else:
        call_cmd = (
            f"{sniffles_cmd} -t {thread} "
            f"-s {min_support} "
            f"-r 100 -n -1 -q 20 -d 1000 -l 30 "
            f"--skip_parameter_estimation "
            f"-m {bam} "
            f"-v {vcf} >> {log} 2>&1"
        )

    run_logged_command(call_cmd, save)


if __name__ == '__main__':
    sys.stderr.write('ERROR! This is a module. See commands with `vault -h`')
    sys.exit(1)
