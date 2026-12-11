No, there isn't a statistically significant relationship between centrality and volutionary conservation across any of the 5 measures.  
Spearman $\rho$ ranges from $-0.114$ to $-0.075$; all $p > 0.05$, between $0.624$ and $0.748$  
PageRank ($\rho = -0.114$, $p = 0.624$) was the strongest corellation, which measures a protein's influence based on both its number of binding partners and how well-connected the partners are. Leaving out RAD51 shifts all five correlations more negatively ($\rho = -0.267$ to $-0.225$), though none become significant ($p = 0.255\text{–}0.340$); this check matters because the seed is a hub by design and pulls the trend upward.  
There are two factors that limit how well this test generalises.
1. Since this is an ego network, every protein was selected for binding RAD51, and it is not a random proteome sample. RAD51 scores as the most conserved protein.
2. The =<1000 aa length filter excluded large mult-domain proteins such as BRCA2, BLM and ATRX. These would behave differently in DNA repair complexes, leaving a biased sample.

Biologists should treat this result as inconclusive and test the centrality conservation hypothesis across the full interactome.
