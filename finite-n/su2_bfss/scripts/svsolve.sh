#!/bin/bash
#SBATCH --ntasks=1 --cpus-per-task=2 --gres=gpu:1 --chdir=/path/to/home/mqm_d6 --output=/path/to/home/mqm_d6/logs/%x-%j.out
# usage: sbatch -J sv<tag> --mem=..G --time=.. svsolve.sh SOLVE_DIR PRECISION_BITS [EPS]   (2026-11-23)
#   GPU SDPB (copy ~/mqm_d6/sdpb-gpu of ~/sdpb-gpu/sdpb-gpu, shared venv read-only) on SOLVE_DIR/problem_exact.dat-s
#   (gram_bench MQM_SOLVE_EXACT_DIGITS); bound = c0 -/+ objValDual from SOLVE_DIR/objective_constant.txt
set -u
D=$1; P=$2; EPS=${3:-1e-30}
export PYTHONPATH=$HOME/mqm_d6/sdpb-gpu SDPB_GPU_SDPA_READ_WORKERS=${SLURM_CPUS_PER_TASK:-2} OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-2}
PY=$HOME/sdpb-gpu/venv/bin/python
cat > $D/param_sv.sdpa <<EOP
200 maxIteration
$EPS epsilonStar
1.0E4 lambdaStar
2.0 omegaStar
-1.0E25 lowerBound
1.0E25 upperBound
0.1 betaStar
0.3 betaBar
0.9 gammaStar
$EPS epsilonDash
$P precision
EOP
echo "start $(date) dir $D precision $P eps $EPS gpu $(nvidia-smi --query-gpu=name --format=csv,noheader)"
$PY -c "import sdpb_gpu, sys; print(\"GPU SDPB from\", sdpb_gpu.__file__)"
/usr/bin/time -v $PY -m sdpb_gpu.sdpa -ds $D/problem_exact.dat-s -o $D/sv_p$P.result -p $D/param_sv.sdpa --noSolution --json $D/sv_p$P.json > $D/sv_p$P.stdout 2> $D/sv_p$P.err
echo "exit=$?"
grep -E "^phase.value|^Iteration|^relative gap|^objValPrimal|^objValDual|^p.feas.error|^d.feas.error|^total time|main loop|failure" $D/sv_p$P.result
cat $D/objective_constant.txt
grep -E "Elapsed|Maximum res" $D/sv_p$P.err
echo "end $(date)"
