# Working with reference genome based breakpoint graphs

# Installation 

`pip install https://github.com/kpalin/vcf2graph.git`

## Creating the breakpoint graphs

Given the SV calls in VCF or bedpe format, one can create graphs by commands such as 

```shell
for i in /mnt/cg38/projects/CRC/Manta_somatic/*.vcf.gz; 
do 
	vcfgraph  create --reference /mnt/cg8/reference-genomes/GRCh38_no_alt/GRCh38_no_alt.fasta.fai --PASSonly --vcf $i --output graphs/Manta_somatic/$(basename $i .vcf.gz).json 
	echo $i done 
done
```

or

```shell
 while read i; do echo create --reference  src/pipeline/grch37_nochr.fai   --bedpe pcawg/consensus_sv/*/open/$i*bedpe.gz --output graphs/pcawg/BRCA/$i.json; done < PCAWG_BRCA_aliquot_ids.lst |xargs -l -P5 vcfgraph
```

These commands will output json formatted breakpoint graphs that can be visualised e.g. with [Cytoscape](https://cytoscape.org/) 


### Output

File `output/all_pairs/Myoma_H3K27ac_SE.candidates.span.bed` contains bed file of the super-enhancers used for the analysis, together with their names.

File `output/all_pairs/Myoma_H3K27ac_SE.distal_links.tsv.gz` is summary of genomic regions moved close to super enhancers. This file has columns, 
1. chromosome, 
2. start position, 
3. end position, 
4. number of samples linked, 
5. name of the Super Enhancer that is within 2mbp from the indicated coordinates, 
6. comma separated list of samples with the link

The per sample outputs are in files such as `output/all_pairs/Myoma_H3K27ac_SE/Myoma_H3K27ac_SE.My_1010T1_12_0724.cuddlysv.somatic.filtered.100bp.span.bed`. This file has columns
1. chromosome, 
2. start position, 
3. end position, 
4. (Ignore)
5. The furthest distance from the super enhancer for this region, considering the shortest possible path formed by the structural variants. (Ignore the fractions, they are leftovers for forcing all graph edges, including ligations, to have strictly positive length.)
6. **The path linking the region and the SE**. The involved SV:s are identified here.
7. Name of the Super Enhancer
8. Chromosome of the super enhancer
9. start position of the super enhancer
10. end position of the super enhancer

## Legal

Files `data/example-4.1-bnd.vcf` `data/example-4.1-sv.vcf` `data/issue_49.vcf` are copied from
`https://github.com/jamescasbon/PyVCF/tree/master/vcf/test` are copyright  "Population Genetics
Technologies Ltd" or maybe "Test data from GATK 1.4-9 and freebayes 0.9.4."
