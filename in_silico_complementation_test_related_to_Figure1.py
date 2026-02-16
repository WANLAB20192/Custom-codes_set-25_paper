
## this program takes text files from whole genome sequence analysis and
## find genes present more than twice in different files
## by GW
## step 1: get unique gene sets from text files using unique_genes, result is a list with all unique gene names from each file. (def unique_genes(file))
## step 2: combine unique gene name lists from all files into a giant list. def unique_genes_list(file_list)
## step 3: count genes in this giant list, generate a common gene list(sorted) that present more than 2 times( or 3,4,5,6 times) in all mutants. def common_genes_multiple_files(file_list)
## step 4: put mutant name and its unique genes set in a dictionary, then put all dictionaries into a list. def genes_mutants_list(files)
## step 5: compare genes in step 3 with genes in dictionary in step 4, get mutant information. def common_genes(path)
## step 6: write into a csv files. def common_genes(path)

import os

def unique_genes(file):
	##this program take text files from whole genome sequence and get unique genes

	with open(file) as data:
		rows = data.readlines()
		unique_genes_list = []
		for row in rows:
			row_list = row.split('\t')
			if row_list[9] not in unique_genes_list:
				unique_genes_list.append(row_list[9])
		return(unique_genes_list)

def unique_genes_list(file_list):
	## this program loop into a files list and combine all unique genes
	## from all files into a single list
	unique_genes_list_combined = []
	for files in file_list:
		unique_genes_list_each = unique_genes(files)
		del unique_genes_list_each[0]
		unique_genes_list_combined = unique_genes_list_combined + unique_genes_list_each
	return(unique_genes_list_combined)

def common_genes_multiple_files(file_list):
	## this program find genes present more than twice from multiple csv files
	unique_genes_list_combined_results = unique_genes_list(file_list)
	unique_genes_list_combined_results.sort()
	common_genes = []
	for genes in unique_genes_list_combined_results:
		genes_no = unique_genes_list_combined_results.count(genes)
		## this number can be changed depending on need
		if genes_no >= 2:
			common_genes.append(genes)
	common_genes_sorted = sorted(common_genes, key = common_genes.count, reverse = True)
	print(common_genes_sorted)
	return(common_genes_sorted)


def genes_mutants_list(files):
	all_unique_genes_mutant_genes_list =[]
	for file_name in files:
		files_with_path = path + '/' + file_name
		## this place need to change depending on file name
		mutant = file_name.replace('_homozygous_variants_final.txt', '')
		with open(files_with_path) as data:
			rows = data.readlines()
			unique_genes_list = []
			unique_genes_mutant_genes ={}
			for row in rows:
				row_list = row.split('\t')
				if row_list[9] not in unique_genes_list:
					unique_genes_list.append(row_list[9])
			del unique_genes_list[0]
			unique_genes_mutant_genes['mutants'] = mutant
			unique_genes_mutant_genes['unique_genes'] = unique_genes_list
		all_unique_genes_mutant_genes_list.append(unique_genes_mutant_genes)
	print(all_unique_genes_mutant_genes_list)
	return(all_unique_genes_mutant_genes_list)



def common_genes(path):
	## this program will get all files from a directory into a list
	files = os.listdir(path)
	## remove wierd .DS_Store in the directory
	##files.remove('.DS_Store')
	files_with_path =[]
	## append path information into files
	for file_name in files:
		files_with_path_result = path + '/' + file_name
		files_with_path.append(files_with_path_result)

	## get common genes list
	common_genes_sorted = common_genes_multiple_files(files_with_path)

	## get mutants with with unique genes
	all_unique_genes_mutant_genes_list = genes_mutants_list(files)

	## write into csv files
	common_genes_sorted_unique =[]
	# first get unique gene sets in common_genes
	for genes in common_genes_sorted:
		if genes not in common_genes_sorted_unique:
			common_genes_sorted_unique.append(genes)

	print(common_genes_sorted_unique)
	## compare common genes with all_unique_genes_mutant_genes_list to get the mutant information
	with open(result_path + '/' + 'mutants_genes_result.csv', 'w') as results:
		results.write('genes' + ',' + 'mutant' + '\n')
	## write into a csv file
	for genes in common_genes_sorted_unique:
		mutants =[]
		for mutant_genes_dictionary in all_unique_genes_mutant_genes_list:
			if genes in mutant_genes_dictionary['unique_genes']:
				mutants.append(mutant_genes_dictionary['mutants'])
		for mutant in mutants:
			with open(result_path + '/' + 'mutants_genes_result.csv', 'a') as results:
				results.write(genes + ',' + mutant + '\n')


path = '<data/mutants_homozygous_variants_final.txt>'
result_path = '<results directory>'
common_genes(path)
