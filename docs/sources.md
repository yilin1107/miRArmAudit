# Public input sources and terms

The [MIT license](../LICENSE) covers the original software. External collections retain their own terms. The software retrieves public inputs when requested and checks their SHA-256 values. The release contains no copies of the source datasets.

| Component | Where to obtain it | Use and attribution |
| --- | --- | --- |
| Synthetic mixtures | [GSE94585](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE94585) and [frozen source revision](https://github.com/rspengle/CrossU01_exRNA_Manuscript2017/tree/e055602f59d3ff76ee051d59d7ebfd9b90028686/data) | Credit [Giraldez et al.](https://doi.org/10.1038/nbt.4183). See the [upstream notice](https://github.com/rspengle/CrossU01_exRNA_Manuscript2017/blob/e055602f59d3ff76ee051d59d7ebfd9b90028686/LICENSE). The benchmark reads the cleaned metadata, formulation annotations and mapped counts from their source. |
| miRBase 23.1 | [Mature products](https://mirbase.org/download/mature.fa) and [hairpins](https://mirbase.org/download/hairpin.fa) | [Public-domain notice](https://mirbase.org/download/CURRENT/LICENSE/). Cite [miRBase](https://doi.org/10.1093/nar/gkag1249). The current links may change. Use pinned files if the online version changes. |
| RNAcentral 28.0 | [MirGeneDB FASTA](https://ftp.ebi.ac.uk/pub/databases/RNAcentral/releases/28.0/sequences/by-database/mirgenedb.fasta.gz) and [database mapping](https://ftp.ebi.ac.uk/pub/databases/RNAcentral/releases/28.0/id_mapping/database_mappings/mirgenedb.tsv) | [RNAcentral CC0 terms](https://docs.rnacentral.org/license.html). Cite [RNAcentral](https://doi.org/10.1093/nar/gkaf1329) and [MirGeneDB](https://doi.org/10.1093/nar/gkae1094). |

The reference builder restricts records to human products, represents U as T, and checks ordered arm matches within compatible precursors. Record the policy, source digests and any name exclusions when reporting a result. Terms for an external article, web page, custom selection or archived study table may differ from the terms for the downloaded reference files.
