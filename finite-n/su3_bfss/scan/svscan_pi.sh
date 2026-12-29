#!/bin/bash
#SBATCH --ntasks=1 --cpus-per-task=8 --gres=gpu:1 --chdir=/path/to/home/mqm_su3 --output=/path/to/home/mqm_su3/logs/%x-%j.out
# 2026-11-27: svscan.py on workstation B's RTX 5080 (16 GB): DIR N KS OUT [STOP_AFTER seconds, 0 = none]. Directions in any
# DIR/svscan<N>*.jsonl are skipped (cluster B's results are copied in as such files); claims under DIR/svscan<N>/claims.
# usage: sbatch -J svL12p --mem=80G -t 48:00:00 svscan_pi.sh DIR N KS OUT [STOP]
set -u; D=$1; N=$2; KS=$3; OUT=$4; STOP=${5:-0}
export PYTHONPATH=$HOME/mqm_su3/sdpb-gpu SDPB_GPU_SDPA_READ_WORKERS=${SLURM_CPUS_PER_TASK:-8} OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-8}
echo "start $(date) host $(hostname) gpu $(nvidia-smi --query-gpu=name,memory.total --format=csv,noheader | head -1) job ${SLURM_JOB_ID:-none} dir $D N $N out $OUT stop $STOP"
echo "ks $KS"
/usr/bin/time -v $HOME/sdpb-gpu/venv/bin/python $HOME/mqm_su3/svscan.py $D $N $OUT --precision 384 --eps 1e-15 --maxit 400 \
  --stop-after $STOP --ks $KS 2> $OUT.time
echo "exit=$? $(date)"
grep -E "Elapsed|Maximum res" $OUT.time
