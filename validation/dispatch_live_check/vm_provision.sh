#!/usr/bin/env bash
# Run ON the VM (Ubuntu 22.04) as the ordinary user, once: system packages, Miniforge, Vina 1.2.5 and a single-node Slurm
# with accounting off. Idempotent enough for one retry. A safety shutdown is scheduled so a forgotten VM stops.
set -euo pipefail
sudo shutdown -P +300 "dispatch live check: safety shutdown" >/dev/null 2>&1 || true
# a freshly booted VM's resolver can take a minute to answer: IPv4 only, with retries
for i in 1 2 3 4 5 6; do sudo apt-get update -y -o Acquire::ForceIPv4=true && break || sleep 15; done
sudo DEBIAN_FRONTEND=noninteractive apt-get install -y -o Acquire::ForceIPv4=true rsync curl ca-certificates bzip2 munge slurm-wlm slurm-client

# Miniforge in the user's home; `conda` on the default PATH of non-interactive shells
if [ ! -x "$HOME/miniforge3/bin/conda" ]; then
  curl -fsSL -o /tmp/mf.sh https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-Linux-x86_64.sh
  bash /tmp/mf.sh -b -p "$HOME/miniforge3"
fi
sudo ln -sf "$HOME/miniforge3/bin/conda" /usr/local/bin/conda

# Vina 1.2.5 release binary
sudo curl -fsSL -o /usr/local/bin/vina https://github.com/ccsb-scripps/AutoDock-Vina/releases/download/v1.2.5/vina_1.2.5_linux_x86_64
sudo chmod +x /usr/local/bin/vina

# single-node Slurm, accounting off (so sacct is unavailable, as on many small sites)
H=$(hostname -s)
sudo mkdir -p /var/spool/slurmd /var/spool/slurmctld /var/log/slurm
sudo chown slurm:slurm /var/spool/slurmd /var/spool/slurmctld /var/log/slurm
sudo tee /etc/slurm/slurm.conf >/dev/null <<EOF
ClusterName=vmtest
SlurmctldHost=$H
MpiDefault=none
ProctrackType=proctrack/linuxproc
ReturnToService=2
SlurmctldPidFile=/run/slurmctld.pid
SlurmdPidFile=/run/slurmd.pid
SlurmdSpoolDir=/var/spool/slurmd
SlurmUser=slurm
StateSaveLocation=/var/spool/slurmctld
SwitchType=switch/none
TaskPlugin=task/none
SchedulerType=sched/backfill
SelectType=select/cons_tres
SelectTypeParameters=CR_Core
AccountingStorageType=accounting_storage/none
JobCompType=jobcomp/none
JobAcctGatherType=jobacct_gather/none
SlurmctldLogFile=/var/log/slurm/slurmctld.log
SlurmdLogFile=/var/log/slurm/slurmd.log
NodeName=$H NodeAddr=127.0.0.1 CPUs=4 RealMemory=15000 State=UNKNOWN
PartitionName=debug Nodes=$H Default=YES MaxTime=INFINITE State=UP
EOF
sudo create-munge-key -f >/dev/null 2>&1 || true
sudo systemctl enable --now munge
sudo systemctl enable --now slurmctld
sudo systemctl enable --now slurmd
sleep 5
sinfo
echo "provision done: $(date -u +%FT%TZ)"
