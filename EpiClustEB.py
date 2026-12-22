#!/usr/bin/env python
import os
import sys

# So that the imports work
script_dir = os.path.dirname(os.path.abspath(__file__))
sys.path.append(script_dir)

# Arguments for the different subcommands
def parse_args():
	'''Parse arguments given to script'''

	import argparse
	parser = argparse.ArgumentParser(description="EpiClustEB: SNP-based transmission clustering of enterobacteria")
	subparsers = parser.add_subparsers(help="sub-command help", dest="subcommand")

	# Module for mapping, calling, depth, coverage and SNP filtering with snippy
	map_parser = subparsers.add_parser("map_calling", help=("Runs snippy for mapping, variant calling and obtains coverage report. It requires a table with the ST"))
	map_parser.add_argument("-st", "--st_tab", dest="st_tab", required=True,         help=("TSV table with three mandatory columns: SAMPLE, ST and DIR. One line per sample. DIR is the path to the directory containing the clean fastq files of that sample. The header must be named exactly 'SAMPLE', 'ST' and 'DIR'."))
	map_parser.add_argument("-r", "--refs_dir", dest="refs_dir",
		default=os.path.join(script_dir, "references"),
		help=("Directory with the references (STXX_ref*_assembly_fixstart.fasta). "
		"Default: %(default)s"))
	map_parser.add_argument(
		"-o", "--outdir", dest="outdir", default=".",
		help="Output directory (STXX_epi/ subfolders are created). Default: .")
	map_parser.add_argument(
		"--refmap", dest="refmap", default=None,
		help=("Optional 2-column TSV (ST<TAB>fasta_name) to force which "
			"reference to use when there is more than one for the same ST "
			"(e.g. ST11, ST307). If not given, ref1 is used by default"))
	map_parser.add_argument(
		"--minfrac", dest="minfrac", default="0.9",
		help="Minimum fraction of reads supporting the alt allele (Snippy --minfrac). Default=0.9")
	map_parser.add_argument(
		"--mincov", dest="mincov", default="10",
		help="Minimum number of reads supporting the alt allele (Snippy --mincov). Default=10")
	#map_parser.add_argument(
	#	"--java_mem", dest="java_mem", default="4G",
	#	help="Java memory for Qualimap (e.g. 4G, 8G). Default=4G")
	map_parser.add_argument(
		"--copy_files", dest="copy_files", action="store_true",
		help=("Copy the fastq files instead of creating symbolic links. "
			"Useful if the original files are on a different file system "
			"or if the data are going to be moved. Default: creates links to save space."))
	map_parser.add_argument(
		"--force", dest="force", action="store_true",
		help=("Force Snippy to run again even if the output already exists. Without --force, samples with complete output are skipped (incremental mode)"))
	# We add the --jobs argument to control how many samples are processed in parallel
	map_parser.add_argument(
		"-j", "--jobs", dest="jobs", type=int, default=2,
		help="Number of samples to process simultaneously in parallel. Default=2")
	map_parser.add_argument(
		"-t", "--threads", dest="threads", default="1")
	map_parser.add_argument(
		"-v", "--verbose", dest="verbose", action="store_true",
		help="Print the commands that are run")SnpCoreAln_Updated.py
		
	## Coverage: optional because it is already run within snippy, but kept in case that step fails
	cov_parser = subparsers.add_parser("coverage", help=("To obtain .coverage and .meancov files, necessary for snp_alignment."))
	cov_parser.add_argument("-p", "--prefix", dest="prefix", help=("Sample prefix"))
	
	
	### snpcore_parser: transmission part, runs snippy-core and builds the multiple alignment ###
	snpcore_parser = subparsers.add_parser("snp_alignment", help=(
		"It takes as --indir parameter the directory containing the output folders of map_calling, a specific folder, or a list of folders with the map_calling output: epiclusteb snp_alignment --threads 5 --indir ./ | epiclusteb snp_alignment --threads 5 --indir ST15_epi/ | epiclusteb snp_alignment --threads 5 --indir dataset1/ST15_epi/ dataset2/ST15_epi  | 1. Filters the samples with good coverage and depth to build the SNP alignment for the epidemiological analysis 2. Copies the necessary files of the samples that pass the filters to zEPI_analysis_passFilters 3. Runs snippy-core to build the SNP alignment of the chromosome only, per ST. snippy-core outputs the SNP alignment (.snps.aln) and the alignment of all the genome positions (.full.aln) 4. From the full.aln file, filters the low-complexity regions detected by dustmasker (output: _masked) 5. Runs Gubbins to mask the recombinant regions. The final output is: ST{}_gubbins_SNPfilt.filtered_polymorphic_sites.fasta"))
	snpcore_parser.add_argument(
		"-i", "--indir", dest="indir", required=True,nargs="+",
		help=("It takes as --indir parameter the directory containing the output folders of map_calling, a specific folder, or a list of folders with the map_calling output: epiclusteb snp_alignment --threads 5 --indir ./ | epiclusteb snp_alignment --threads 5 --indir ST15_epi/ | epiclusteb snp_alignment --threads 5 --indir dataset1/ST15_epi/ dataset2/ST15_epi  | 1. Filters the samples with good coverage and depth to build the SNP alignment for the epidemiological analysis"))
	snpcore_parser.add_argument(
		"-r", "--refs_dir", dest="refs_dir",
		default=os.path.join(script_dir, "references"),
		help=("Directory with the chromosomal references "
		"(ST<N>_ref*_assembly_fixstart.Chrom.fasta). "
		"Default: %(default)s"))
	snpcore_parser.add_argument(
		"--min_cov10x", dest="min_cov10x", type=float, default=90.0,
		help="Minimum %% of the chromosome covered at >=10X. Default=90")
	snpcore_parser.add_argument(
		"--min_depth", dest="min_depth", type=float, default=30.0,
		help="Minimum mean depth over the chromosome. Default=30X")
	snpcore_parser.add_argument(
		"--min_samples", dest="min_samples", type=int, default=4,
		help=("Recommended minimum number of samples for Gubbins to be reliable "
		"(it only issues a warning, it does not block the execution). Default=4"))
	snpcore_parser.add_argument('-o', '--outdir', default=None,dest="outdir",help=("Name of the output folder for the analysis. Include it when analysing several datasets"))
	snpcore_parser.add_argument(
		"-t", "--threads", dest="threads", default="1")
	snpcore_parser.add_argument(
		"-v", "--verbose", dest="verbose", action="store_true")
		
	# SNP-dists: module to run snp-dists and obtain the distances from the SNP alignment
	snpdist_parser = subparsers.add_parser("distance", help=("Run it in the output folder of snp_alignment: zEPI_analysis_passFilters. Runs snp-dists to obtain the snp distance using the snp alignment. Output files: ST{}"))
	snpdist_parser.add_argument("-f", "--algn_file", dest="algn_file", help=("Fasta file containing the SNP alignment obtained from snippy-core. Use, when possible, the filtered alignments with the extension ST{}_gubbins_SNPfilt.filtered_polymorphic_sites.fasta"))
	# There is a bug that makes the matrix come out wrong when threads are used. This option is disabled
	#snpdist_parser.add_argument("-t", "--threads", dest="threads", default=5)
	
	
	# Module to obtain the transmission clusters from the distances
	clusters_parser = subparsers.add_parser("clusters", help=("Groups the samples into transmission clusters from the distance table. It produces two outputs: $PREFIX.cluster_samples_list.tsv (one cluster per row, with the list of samples) and $PREFIX.cluster_samples_table.tsv (one sample per row, with the corresponding cluster in another column)."))
	clusters_parser.add_argument("--dist_tab", dest="dist_tab", default=".snp_dist.tsv", help=("Distance table. It does not work with the matrix. E.g.: ST15_gubbins_SNPfilt.filtered_polymorphic_sites.snp_dist.tsv"))
	clusters_parser.add_argument("--threshold", dest="threshold", default="25", help=("Max distance to group samples in the same transmission cluster. Default: 25"))
	clusters_parser.add_argument("--linkage", dest="linkage", choices=["single", "complete"], default="single", help=("Clustering algorithm. complete: pairwise distance in all samples is below the threshold. Single: a sample is included in a cluster if the distance between another sample is below the threshold (enables chaining). Default=single"))
	clusters_parser.add_argument("--old_list", dest="old_tab", default=None, help=("Table containing the old clusters enumeration from a previous analysis. Allows maintaining the cluster numbering. Eg.: STXX_gubbins_SNPfilt.filtered_polymorphic_sites.snp_dist.tsv "))
	
	# If no command is given, show the help directly
	if len(sys.argv) == 1:
		parser.print_help()
		sys.exit(1)


	args = parser.parse_args()
	return args
	
# Define where each subcommand is imported from
def RunSubcommand(args):
	''' Run subcommand with proper arguments'''
	# From each module in the PipeModules folder, the name of the function
	# that runs the command is imported
	# Execute subcommand
	if args.subcommand == "fastclean":
		from PipeModules.FastClean import FastClean
		FastClean(args)
		
	# Mapping and variant calling with Snippy
	elif args.subcommand == "map_calling":
		from PipeModules.Snippy import MapCalling
		MapCalling(args)
	
	# coverage
	elif args.subcommand == "coverage":
		from PipeModules.Coverage import RunQualimap
		RunQualimap(args)
	
	# Run the SNP alignment (snippy-core, dustmasker filtering and Gubbins)
	elif args.subcommand == "snp_alignment":
		from PipeModules.SnpCoreAln import MultifastaAln
		MultifastaAln(args)
		
	# Run snp-dists to obtain the SNP distances
	elif args.subcommand == "distance":
		from PipeModules.Snpdists import RunSnpdists
		RunSnpdists(args)
	
	# Run the clusters script
	elif args.subcommand == "clusters":
		from PipeModules.Clusters import RunClusters
		RunClusters(args)

def main():
	print("EpiClustEB is running...")
    # Parse args
	args = parse_args()
	RunSubcommand(args)


if __name__ == "__main__":
	main()
