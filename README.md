NF-Core RNAseq project

Paper I looked at: 
Brown, T. A., Chalisey, A., Jiang, J., & O'Callaghan, C. A. (2026). Oxidized LDL Induces Pro-Inflammatory Transcriptomic and Epigenomic Responses in Human CD4+ T Cells. FASEB journal : official publication of the Federation of American Societies for Experimental Biology, 40(4), e71571. https://doi.org/10.1096/fj.202503657R


Goal: Run the RNA SRR files through the NF-Core RNAseq pipeline. Analyze the results.


Steps for pipeline:
1. Understand Data
2. Set up SDSC Expanse Terminal
3. Downloading FASTQ files
4. Running Pipeline
5. Download results to own computes

-----
1. Data: 
The research study I studied has 2 condition groups: oxLDL and Buffer.

oxLDL SRR files: SRR32051509, SRR32051510, SRR32051511

Buffer SRR files: SRR32051512, SRR32051513, SRR32051514

-------
2. SDSC Expanse terminal:
Need username, Slurm account/allocation, Project Directory

Get a shell:

Option A = Browser shell
Log in to the Expanse portal (Open OnDemand) with ACCESS credentials and open Clusters > Expanse Shell Access.

Option B = SSH from a laptop. When I was running this program, the SSH key was not functional so I chose Option A.

<img width="1288" height="715" alt="Screenshot 2026-11-27 at 12 18 31 PM" src="https://github.com/user-attachments/assets/58bc9d2a-ede2-4ba4-b7da-9f405b5a9d83" />

Confirm the account and modules:

<img width="493" height="90" alt="Screenshot 2026-11-27 at 12 48 45 PM" src="https://github.com/user-attachments/assets/8793664f-d00d-41d4-9924-a2bb07e46751" />

-------
3. Download the FASTQ files:

Work inside the project directory.

<img width="610" height="189" alt="Screenshot 2026-11-27 at 12 51 23 PM" src="https://github.com/user-attachments/assets/5f0b75b3-a56b-4095-9b16-6456f67f3f37" />

The next block of code will run inside an sbatch script. Each job writes a sra_dl_<jobid>_*.log. Check them:

<img width="331" height="95" alt="Screenshot 2026-11-27 at 12 52 52 PM" src="https://github.com/user-attachments/assets/f26948cb-b160-413a-b9aa-528a09d7a79e" />

Each SRR sample should have two files as the RNA data was paired. This may not always be the case depending on the study. However, this block is important to check if all the correct files are downloaded.

--------
4. Pipeline

For my project, I choose to work with the nf-core/rnaseq pipeline, specifically the STAR/Salmon pathway. The Brown et al. study ran STAR alignment manually.

Flowchart for how the pipeline works:

<img width="710" height="320" alt="Screenshot 2026-11-27 at 12 56 34 PM" src="https://github.com/user-attachments/assets/4bc30ee4-7ec7-4c18-a8b0-0315b406f5ed" />

Step 1 of running the pipeline: Samplesheet

Use absolute paths; set strandedness to match the library, or auto:

<img width="617" height="170" alt="Screenshot 2026-11-27 at 12 58 30 PM" src="https://github.com/user-attachments/assets/f030143a-a2f3-463d-a12e-4cd52b815293" />

Step 2: Launch with sbatch

--aligner star_salmon is running every step on that path.

<img width="617" height="279" alt="Screenshot 2026-11-27 at 1 00 32 PM" src="https://github.com/user-attachments/assets/9e1f2efc-eafc-4c04-a8ad-7d47ae59f985" />
<img width="275" height="81" alt="Screenshot 2026-11-27 at 1 01 34 PM" src="https://github.com/user-attachments/assets/1b601667-42e6-4be5-8736-49c3001609dc" />
<img width="622" height="218" alt="Screenshot 2026-11-27 at 1 00 57 PM" src="https://github.com/user-attachments/assets/4ea84998-d350-4d5a-8769-1b92e6671683" />

The pipeline produces 
- star_salmon/salmon.merged.gene_counts.tsv: gene counts (the only file this project needs)
- multiqc/star_salmon/multiqc_report.html: QC summary (read quality, alignment rate, strandedness, duplication).
- *.gene_tpm.tsv
- *.gene_lengths.tsv
- *.gene_counts_length_scaled.tsv
- *.gene_counts_scaled.tsv
- salmon_tx2gene.tsv
- BAMs.

-----------
5. Downloaded results onto own laptop

First step is to identify what files you wish to download. For my project, I downloaded the Gene Counts, HTML, Gene Length, and Gene TPM. I however only used the Gene Counts file.

Confirm in Expanse terminal that the file you want exists and is available after the pipeline ran.
<img width="607" height="59" alt="Screenshot 2026-11-27 at 1 14 16 PM" src="https://github.com/user-attachments/assets/c09f3f1f-fe97-46d0-9bc5-007233975e99" />

Download with portal file browser:
1. In Expanse, click Files to see the home directory
2. Click on "Change Directory" and edit the pathname: /expanse/lustre/projects/gtw111/<your_username>/rnaseq_run/results/star_salmon
3. Find your result file in the list and click on it once
4. Click on "Download" in the top right

The gene counts table is only a few MB, so it should download normally. Then check if your file is downloaded on the computer.
