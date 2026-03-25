#!/usr/bin/env python3
"""
preprocess.py - RNA-seq QC and trimming wrapper

Runs FastQC on raw reads and Trimmomatic for adapter/quality trimming.

Usage:
    python preprocess.py --input data/raw/ --output data/trimmed/ --threads 8
"""

import argparse
import subprocess
import os
import glob
import logging

logging.basicConfig(level=logging.INFO, format='%(asctime)s [%(levelname)s] %(message)s')
log = logging.getLogger(__name__)


def run_fastqc(input_dir: str, output_dir: str, threads: int) -> None:
    """Run FastQC on all FASTQ files in input_dir."""
    fastq_files = glob.glob(os.path.join(input_dir, '*.fastq.gz'))
    if not fastq_files:
        fastq_files = glob.glob(os.path.join(input_dir, '*.fq.gz'))

    if not fastq_files:
        log.warning('No FASTQ files found in %s', input_dir)
        return

    qc_dir = os.path.join(output_dir, 'fastqc_reports')
    os.makedirs(qc_dir, exist_ok=True)

    cmd = ['fastqc', '--outdir', qc_dir, '--threads', str(threads)] + fastq_files
    log.info('Running FastQC on %d files...', len(fastq_files))
    subprocess.run(cmd, check=True)
    log.info('FastQC reports saved to %s', qc_dir)


def run_trimmomatic(input_dir: str, output_dir: str, threads: int,
                    adapter_file: str = 'TruSeq3-PE.fa') -> None:
    """
    Run Trimmomatic on paired-end FASTQ files.
    Expects files named *_R1.fastq.gz and *_R2.fastq.gz.
    """
    r1_files = sorted(glob.glob(os.path.join(input_dir, '*_R1.fastq.gz')))

    if not r1_files:
        log.warning('No paired-end R1 files found — skipping Trimmomatic')
        return

    trim_dir = os.path.join(output_dir, 'trimmed')
    os.makedirs(trim_dir, exist_ok=True)

    for r1 in r1_files:
        r2 = r1.replace('_R1.fastq.gz', '_R2.fastq.gz')
        sample = os.path.basename(r1).replace('_R1.fastq.gz', '')

        if not os.path.exists(r2):
            log.warning('R2 file not found for %s, skipping', sample)
            continue

        out_r1 = os.path.join(trim_dir, f'{sample}_R1_trimmed.fastq.gz')
        out_r2 = os.path.join(trim_dir, f'{sample}_R2_trimmed.fastq.gz')
        out_r1_unp = os.path.join(trim_dir, f'{sample}_R1_unpaired.fastq.gz')
        out_r2_unp = os.path.join(trim_dir, f'{sample}_R2_unpaired.fastq.gz')

        cmd = [
            'trimmomatic', 'PE',
            '-threads', str(threads),
            r1, r2,
            out_r1, out_r1_unp,
            out_r2, out_r2_unp,
            f'ILLUMINACLIP:{adapter_file}:2:30:10:2:keepBothReads',
            'LEADING:3', 'TRAILING:3',
            'SLIDINGWINDOW:4:15', 'MINLEN:36'
        ]

        log.info('Trimming sample: %s', sample)
        subprocess.run(cmd, check=True)

    log.info('Trimming complete. Output in %s', trim_dir)


def main():
    parser = argparse.ArgumentParser(description='RNA-seq preprocessing: FastQC + Trimmomatic')
    parser.add_argument('--input',   required=True, help='Directory with raw FASTQ files')
    parser.add_argument('--output',  required=True, help='Output directory')
    parser.add_argument('--threads', type=int, default=4, help='Number of threads (default: 4)')
    parser.add_argument('--adapters', default='TruSeq3-PE.fa', help='Adapter file for Trimmomatic')
    parser.add_argument('--skip-fastqc', action='store_true', help='Skip FastQC step')
    args = parser.parse_args()

    os.makedirs(args.output, exist_ok=True)

    if not args.skip_fastqc:
        log.info('=== Step 1: FastQC ===')
        run_fastqc(args.input, args.output, args.threads)

    log.info('=== Step 2: Trimmomatic ===')
    run_trimmomatic(args.input, args.output, args.threads, args.adapters)

    log.info('Preprocessing complete.')


if __name__ == '__main__':
    main()
