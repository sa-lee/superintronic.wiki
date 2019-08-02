This is a design document for `superintronic`  package. It contains an overview of what interface looks like right now, where I want it go, what I need to do to complete and write this project up and a discussion of some research ideas. 

## What’s there so far?
### Data Wrangling
The following are what set up our intron-exon regions linked to genes, expand them into intron-exon ranges and intersect them with our ranges. 
`collect_parts()`
`unnest_parts()`
`join_parts()`

Any filtering or summarisation can be done directly with plyranges.

### Coverage estimation
This does the work of estimating coverage over ranges directly from BAM files. 
`compute_coverage_long()`

Allows for you to add in an experimental design matrix (if not already specified) 
`join_design()`

### Coverage summarisation
I have found that for most simple cases the plyranges toolkit of group_by() + summarise() is sufficient for purposes. 

There’s also the `rangle()` interface, which enables a summarisation of any variable associated with a range over an arbitrary index, like a gene_id or a transcript_id.  This works by evaluating any valid R function over subsets (like a gene) within a key (like a sample or library). This returns a new GRanges collapsed over the index, and has columns corresponding to the key, index, and the summaries which I am calling  `ranglers()` .

What are the `ranglers()` so far? 

* `lumpy()` variance of tiled means 
* `bumpy()` variance of tiled variance
* `crossing_points()` the number of times a value lies above it’s mean
* `flat_spots()` the number of times a value is equal to zero
* `count_grams()` local histogram features, compute a tiled sum then find compute min, max, median, q1, q3, mean, var
* `fiver()` raw five number summary of a value over the index
* `max_mean_shift()` max difference in rolling means, returns the difference and location
* `max_var_shift()` max difference in rolling variances, returns the difference and location

The `rangle()` API is a modified version of the split-apply-combine workflow for data analysis I’m calling rangle - join - rangle

For the intron retention analysis we have computed before, the workflow looks like this:

1. Compute coverage over samples and overlap with intron/exon regions within each gene
2. rangle once over parts by each sample computing  mean, standard deviation of coverage for each gene within each sample.
3. Filter and summarise  to compute mean of exon_means as a wide data frame.
4. Join results from 3. onto 1.
5. rangle  on 4.)  compute crossing_points() (number of bases above the exon mean) 

### Visualisation
There are two light-weight functions `view_coverage()` which produces a track plot of coverage, and `view_segments()` that produces annotations as a track. They can be combined using the `\` operator for laying out tracks. 


## What’s next?
To make the package feature complete and make it into a publishable form, I would like to explore a few areas in the next iteration of the package. 


### 1. Interrogating/integrating results

Based on feedback that Charity has received in her talks, there are two additional features that seem to be of interest to most people:

	* Looking at the actual sequence of reads that were of an ‘interesting’ gene. This can be done in a deferred way already with plyranges:
```r
	read_bam("bam.bam") %>%
	   filter_by_overlaps(feature) %>%
	   select(seq) %>%
	   mutate(a_runs = Biostrings::vcountPattern("AAAAA", seq),
	          a_runs_inx = Biostrings::vmatchPattern("AAAAA", seq)
	)
```
	This will load in all the seq part of a BAM file within the overlapped reads as a GRanges object. Then it’s simply a matter of mutating the seq column to compute the number of times a polyA string occurs, and where in the read it occurs.

	* Integrating data from running external sources / the reads themselves. For example, including GC content over covered regions, checking overlap with index results, counting junction reads over covered regions etc.  A few of these like the GC content and junctions can be done already via  plyranges.  We could also think of the index/edgeR results as additional input to ranglers vis API. 

### 2. API for visualisation 

So far we have some simple static coverage, and the ability to make scatter plot matrices via GGally.  With the rangle approach,  there’s an obvious interactive visualisation strategy involving a few steps:

* Take a set of rangled summaries and compute a dimension reduction (if single sample, then can use PCA, multisamples could use muliple factor analysis) over the index, ie looking at genes rather than samples.  
* A simple summary graphic would be to construct a biplot or tour of the rangled values at the gene level. 
* Interaction could be done at the index-level via click to highlight, then linking that to a coverage plot facetted by the keys. The coverage plot could have annotations underneath with horizontal brush for highlighting regions of interest. 
* Ranglers that output regions of interest, could be highlighted on the coverage plot automatically. 
* Sample level plots, could be maybe parallel coordinates plots or just box plots showing distribution of ranglers, or the loadings from PCA/MFA. 
  

### 3. Formalising the rangle-join-rangle strategy

On a technical level this involves subclassing GenomicRanges to include the concept of an index and a key, which allows rangle to be endomorphic. 
It also requires the expansion of join operators available in plyranges to actually include sql like joins.    

### 4.  Other data wrangling options

#### Wide API
The long-form API that is implemented  in plyranges and superintronic, seems to feel pretty unnatural to a lot of ‘old-school’ bioinformaticians. I propose a wide API to represent coverage in a matrix form via the `RaggedExperiment` package:

```r
library(RaggedExperiment)
x <- as(lapply(design$bam, compute_coverage), "CompressedGRangesList")
wide <- RaggedExperiment(x, colData = design)
# coverage over exon/intron parts now becomes
 qreduceSummarizedExperiment(wide, features, fun_to_summarise_cov)
```

Being in matrix form opens up a lot of external packages for doing things  in Bioconductor like using the `iSEE` package.  There’s also an obvious connection here to ranglers, since qreduceSummarizedExperiement is equivalent to our rangle-join-rangle strategy. 
   
#### Extending ranglers

There are a whole bunch of options here, especially model based, like fitting glms to each profile then extracting coefficient estimates. There’s also the original set of scagnostics  based on minimum spanning trees, which shouldn’t be hard to implement using `igraph`.  Also interesting would be to look at bivariate ranglers, like including GC content.  

## Data sets
Mixology dataset 
Joan Heath datasets with known intron signal

## Research questions
For intron retention, the `max_mean_shift` rangler seems like an obvious candidate to look into especially if the shift overlaps an intron/exon boundary. There are also a bunch of model based ranglers that could be included like look at the literature around time series modelling for counts, and around intervention effects. Finding an optimal set of ranglers for a given task is an interesting problem.
