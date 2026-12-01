# Running on AWS

Work in **us-east-1**. The SRA public runs used by both presets sit in the AWS Open Data bucket `s3://sra-pub-run-odp` in that region, so downloads are fast and do not incur cross-region transfer charges. Anonymous access works (`aws s3 cp --no-sign-request`).

Two options are provided. They run identical commands through `bin/run_step.sh` and produce identical tables.

| | A. ParallelCluster | B. Batch |
|---|---|---|
| Scheduler | Slurm | AWS Batch array jobs |
| Storage | FSx for Lustre shared by all nodes | S3; each job stages its own inputs on instance NVMe |
| Setup effort | one YAML file, `pcluster create-cluster` | ECR image, compute environment, job queue, job definition |
| Best for | first runs, debugging, interactive work | repeated or unattended production runs |
| Idle cost | head node + FSx while the cluster exists | none |

## Work stages and resources

Measured on the 73-patient Lazare cohort (local and earlier HPC runs); use them to size jobs.

| step | items | per item | time per item |
|---|---|---|---|
| `prepare` (download, sam-dump, HsMetrics) | every sample (219) | 4 vCPU, 12-16 GB | lymph 2-4 h, tumor/blood 0.5-1 h |
| `pon_normal` | normals (73) | 4 vCPU, 12-16 GB | 1-3 h |
| `pon_merge` | 1 | 4 vCPU, 30 GB | 1-2 h |
| `somatic` (Mutect2 paired) | patients (73) | 8 vCPU, 30 GB | 2-5 h |
| `sites` | 1 | 2 vCPU, 8 GB | minutes |
| `counts` | lymph samples (73) | 2 vCPU, 8 GB | 5-20 min |
| `calls` + figures | 1 | 2 vCPU, 8 GB | minutes |

Data volume: the 219 `.sra` files total about 1.5 TB (lymph 1.05 TB). Panel BAMs total about 0.85 TB (~11.6 GB per patient). With `KEEP_RAW=0` (the default on AWS) each `.sra` is deleted once its BAM exists, so peak storage is the BAMs plus the files being converted.

**Rough cost** for the 73-patient cohort: about 4,500 vCPU-hours, mostly `prepare` and `somatic`. On Spot `c6id`/`m6id` instances that is on the order of USD 100-250 in compute, plus storage (FSx SCRATCH_2 2.4 TB for a few days, or S3 for ~1 TB). Prices change; check the [AWS Pricing Calculator](https://calculator.aws/) for your region and dates before you start.

## Before either option

1. An AWS account with permission to create EC2, S3, IAM and either ParallelCluster or Batch resources.
2. AWS CLI v2 configured (`aws configure`), region `us-east-1`.
3. An S3 bucket for results, e.g. `s3://my-lab-mrd`.
4. Run the two-patient test first (`PATIENTS="P165 P114"`). It costs a few dollars and shows whether downloads, permissions and storage work.

---

## Option A: AWS ParallelCluster

### A1. Create the cluster

```bash
pip install aws-parallelcluster            # on your laptop; version 3.x
# edit aws/parallelcluster/cluster-config.yaml: subnets, key pair, bucket
pcluster create-cluster --cluster-name sdfmrd \
  --cluster-configuration aws/parallelcluster/cluster-config.yaml
pcluster ssh --cluster-name sdfmrd -i ~/.ssh/<key>.pem
```

The config defines a Spot queue `work` (c6id/m6id with local NVMe at `/scratch`), an on-demand queue `ondemand` for the single jobs, and a 2.4 TB FSx for Lustre file system at `/fsx`. Compute nodes start when jobs are queued and stop when idle.

### A2. Install once on the head node

```bash
cd ~
curl -L -O https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-Linux-x86_64.sh
bash Miniforge3-Linux-x86_64.sh -b -p ~/miniforge3
source ~/miniforge3/etc/profile.d/conda.sh
git clone https://github.com/ZHXU81/sdf-ctdna-mrd.git
cd sdf-ctdna-mrd && mamba env create -f env/environment.yml
```

The home directory is shared with the compute nodes, so the conda environment is installed once.

### A3. Configure and download references

Edit the three lines marked `EDIT` in `aws/parallelcluster/pcluster_env.sh` (preset, FSx root, conda path). Then:

```bash
source aws/parallelcluster/pcluster_env.sh
tmux new -s ref
bash bin/00_get_reference.sh        # ~12 GB into /fsx/sdfmrd/ref, 20-40 min
```

### A4. Trial run, then the cohort

```bash
PATIENTS="P165 P114" REMOTE_BG=1 bash aws/parallelcluster/submit_all.sh
squeue -u $USER
```

`REMOTE_BG=1` prepares only the two patients' six samples and adds a `background` job that streams the other 71 lymph samples' site regions from S3. Expected: P165 positive (mVAF about 4.6e-4), P114 negative. Without `REMOTE_BG=1`, a two-patient run would have one background sample per site, below `MIN_BACKGROUND`, and both patients would come out negative.

Then the full cohort:

```bash
bash aws/parallelcluster/submit_all.sh
```

### A5. Failures and results

- Logs: `logs/slurm/sdfmrd_<jobid>_<index>.out`.
- Rerun one item: `sbatch --array=<n> aws/parallelcluster/task.sbatch <step>`, where `n` is the line number in `bash bin/run_step.sh items <step>`.
- Every step skips finished items, so resubmitting `submit_all.sh` after fixes only redoes missing work.
- Results land in `/fsx/sdfmrd/<preset>/results`. Copy them to S3 before deleting the cluster: `aws s3 sync /fsx/sdfmrd/<preset>/results s3://my-lab-mrd/<preset>/results`. SCRATCH_2 file systems are deleted with the cluster.

```bash
pcluster delete-cluster --cluster-name sdfmrd
```

---

## Option B: AWS Batch

### B1. Build and push the container

```bash
AWS_REGION=us-east-1 bash aws/batch/build_and_push.sh
```

The image contains the conda environment and this repository. It prints the ECR image URI.

### B2. Create the Batch resources (console or CLI, once)

1. **IAM job role** `sdfmrd-batch-job-role` (trusted entity: Elastic Container Service Tasks) with the policy in `aws/batch/job-role-policy.json` (replace `<your-bucket>`). The SRA bucket needs no permission.
2. **Launch template** whose user data is `aws/batch/launch-template-userdata.txt`. It mounts instance NVMe at `/scratch`. For instance types without NVMe, give the template a root volume of at least 500 GB instead.
3. **Compute environment**: managed, EC2 Spot, allocation strategy `SPOT_PRICE_CAPACITY_OPTIMIZED`, instance types `c6id`, `m6id`, `r6id`, max vCPUs e.g. 512, the launch template above.
4. **Job queue** `sdfmrd-spot` attached to that compute environment.
5. **Job definition**: edit `<account-id>` in `aws/batch/job-definition.json`, then
   ```bash
   aws batch register-job-definition --cli-input-json file://aws/batch/job-definition.json
   ```

### B3. Submit

```bash
export S3_ROOT=s3://my-lab-mrd/sdfmrd JOB_QUEUE=sdfmrd-spot JOB_DEFINITION=sdfmrd
PRESET=lazare2026 PATIENTS="P165 P114" REMOTE_BG=1 bash aws/batch/submit_batch.sh   # trial
PRESET=lazare2026 bash aws/batch/submit_batch.sh                                      # full cohort
```

The script uploads the sample sheet, submits the reference job if `$S3_ROOT/ref/` is empty, then chains `panel → prepare[] → pon_normal[] → pon_merge → somatic[] → sites → [background] → counts[] → calls`. Each array element downloads only the files its step needs, runs, and uploads its outputs.

### B4. Failures and results

- A failed item writes `$S3_ROOT/<preset>/failed/<step>.<item>` and exits 0, so the chain continues (`CONTINUE_ON_ERROR=1`). Spot interruptions are retried up to 3 times by the job definition.
- Resubmit one item: `bash aws/batch/submit_batch.sh one prepare DF165`.
- Logs are in CloudWatch (`/aws/batch/job`) and in `$S3_ROOT/<preset>/work/logs/`.
- Results: `$S3_ROOT/<preset>/results/`.

## Notes

- **Spot** is fine for every step: items are short and restartable. The ParallelCluster config puts the single jobs (`pon_merge`, `calls`) on on-demand capacity.
- **Network access**: compute nodes need outbound HTTPS (NAT gateway or S3 gateway endpoint) to reach S3 and NCBI. `sam-dump` also fetches reference sequences from NCBI the first time it reads an aligned `.sra`.
- **Private data**: put your own FASTQ or BAM files in your bucket and use `s3://` paths in the sample sheet. Keep the bucket private, enable default encryption, and keep the job role limited to that prefix.
- **Local runs** use the same steps: `bash run_local.sh` on any Linux machine or a single large EC2 instance (e.g. `m6id.8xlarge` with `NPAR=8 THREADS=4`).
