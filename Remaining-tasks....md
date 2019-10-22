I think given my looming deadlines it would be better to be selfish and try to focus on finalising the software and trying to get it on Bioconductor rather than any applications (my initial interest was in the rangle idea, so I could accentuate that aspect).  

So in order to get this package on Bioconductor there’s a few things that I need to add:

- [ ] _Formalising the rangle-join-rangle strategy_
	- [ ] Subclassing GenomicRanges to include the concept of an index and a key, which allows `rangle `to be endomorphic. 
	- [ ] Allowing ranglers to be computed in parallel
	- [ ] Adding bivariate ranglers (to include GC content)
- [ ] Moving BAM reader from _plyranges_ into this package and making it less clunky
- [ ] Implementing simpler NSE programming interface in _plyranges_ via `.data` keyword
- [ ] Contextual visualisations ala `ggbio::plotRangesLinkedToData` to view the ranglers or even just raw data as tracked based static viz. 