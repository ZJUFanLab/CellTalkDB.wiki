# SingleCellSignalR
## User’s Guide


**cell\_signaling()**
---------------------

### Description

Computes “autocrine” or “paracrine” interactions between cell clusters.

### Usage

    cell_signaling(data, genes, cluster, int.type = c("paracrine",  "autocrine"), c.names = NULL, s.score = 0.5, logFC = NULL,  species = c("homo sapiens", "mus musculus"), tol = 0, write = TRUE, verbose = TRUE)

### Arguments

`data`

a data frame of n rows (genes) and m columns (cells) of read or UMI counts (note : rownames(data)=genes)

`genes`

a character vector of HUGO official gene symbols of length n

`cluster`

a numeric vector of length m

`int.type`

“autocrine” or “paracrine”

`c.names`

(optional) cluster names

`s.score`

a number between 0 and 1, the LRscore threshold

`logFC`

a number, the log fold-change threshold for differentially expressed genes

`species`

“homo sapiens” or “mus musculus”

`tol`

a tolerance parameter for balancing between “autocrine” and “paracrine” interactions

`write`

a logical

`verbose`

a logical

### Details

`int.type` must be equal to “paracrine” or “autocrine” exclusively. The “paracrine” option looks for ligands expressed in cluster A and their associated receptors according to LR_db_ that are expressed in any other cluster but A. These interactions are labelled “paracrine”. The interactions that involve a ligand and a receptor, both differentially expressed in their respective cell clusters according to the **edgeR** analysis performed by the **cluster\_analysis()** function, are labelled “specific”.

The “autocrine” option searches for ligands expressed in cell cluster A and their associated receptors also expressed in A. These interactions are labelled “autocrine”. Additionally, it searches for those associated receptors in the other cell clusters (not A) to cover the part of the signaling that is “autocrine” and “paracrine” simultaneously. These interactions are labelled “autocrine/paracrine”.

The `tol` argument allows the user to tolerate a fraction of the cells in cluster A to express the receptors in case `int.type="paracrine"`, that is to call paracrine interactions that are dominantly paracrine though not exclusively. Conversely, it allows the user to reject interactions involving receptors that would be expressed by a small fraction of cluster A cells in case `int.type="autocrine"`. By construction the association of these two options covers all the possible interactions and increasing the `tol` argument allows the user to move interactions from “autocrine” to “paracrine”.

If the user does not set `c.names`, the clusters will be named from 1 to the maximum number of clusters (cluster 1, cluster 2, …). The user can exploit the `c.names` vector in the list returned by the **cell\_classifier()** function for this purpose. The user can also provide her own cluster names.

`s.score` is the threshold on the LRscore. The value must lie in the \[0;1\] interval, default is 0.4 to ensure confident ligand-receptor pair identifications (see our publication). Lower values increase the number of putative interactions while increasing the false positives. Higher values do the opposite.

`logFC` is a threshold applied to the log fold-change (logFC) computed for each gene during the differential gene expression analysis. Its default value is log2(1.5) It further selects the differentially expressed genes (>logFC) after the p-value threshold imposed in the function **cluster\_analysis()** below.

`species` must be equal to “homo sapiens” or “mus musculus”, default is “homo sapiens”. In the case of mouse data, the function converts mouse genes in human orthologs (according to Ensembl) such that LR_db_ can be exploited, and finally output genes are converted back to mouse.

If `write` is TRUE, then the function writes a text file that reports the interactions in the _cell-signaling_ folder. This file is a 4-column table: ligands, receptors, interaction types (“paracrine”, “autocrine”, “autocrine/paracrine” and “specific”), and the associated LRscore.

Remarks: this function can be used with any `data` table associated with corresponding `genes` and `cluster` vectors, meaning that advanced users can perform their own data normalization and cell clustering upfront. In case, the function **cluster\_analysis()** was not executed, this function would work but “specific” interactions would not be annotated as such.

### Value

The function returns “autocrine” or “paracrine” interaction lists.

### Example

     data=matrix(runif(1000,0,1),nrow=5,ncol=200)
     rownames(data) = c("A2M","LRP1","AANAT","MTNR1A","ACE")
     cluster=c(rep(1,100),rep(2,100))
     cell_signaling(data,rownames(data),cluster,int.type="paracrine",write=FALSE)

* * *

**inter\_network()**
--------------------

### Description

Computes intercellular gene networks.

### Usage

    inter_network = function(data,genes,cluster,signal,c.names=NULL,species=c("homo sapiens","mus musculus"),write=TRUE,verbose=TRUE)

### Arguments

`data`

a data frame of n rows (genes) and m columns (cells) of read or UMI counts (note : rownames(data)=genes)

`genes`

a character vector of HUGO official gene symbols of length n

`cluster`

a numeric vector of length m

`signal`

(optional) a list (result of the **cell\_signaling()** function)

`c.names`

(optional) cluster names

`species`

“homo sapiens” or “mus musculus”

`write`

a logical (if TRUE writes graphML and text files for the interface network)

`verbose`

a logical

### Details

`signal` is a list containing the cell-cell interaction tables. It is the result of the **cell\_signaling()** function.

If the user does not set `c.names`, the clusters will be named from 1 to the maximum number of clusters (cluster 1, cluster 2, …). The user can exploit the `c.names` vector in the list returned by the **cell\_classifier()** function for this purpose. The user can also provide her own cluster names.

`species` must be equal to “homo sapiens” or “mus musculus”. In the case of mouse data, the function converts mouse genes in human orthologs (according to Ensembl) such that the Reactome/KEGG interaction database can be exploited, and finally output genes are converted back to mouse.

If `write` is TRUE, then the function writes four different files. A graphML file in the _cell-signaling_ folder for intercellular interactions between each pair of clusters named “intercell\_network\_Z1\-Z2.graphml”, where Z1 and Z2 are the _c.names_ of the clusters. A graphML file in the _cell-signaling_ folder that contains a compilation of all the intercellular, ligand-receptor interactions named “full-intercellular-network.graphml”. A text and a graphML file in the _networks_ folder containing the intracellular network for each cell cluster named “intracell\_network\_Z.txt” and “intracell\_network\_Z.graphml”, where Z is the _c.names_ of the cluster.

### Value

The function returns a list containing the tables of interaction between two cell types and the table for the full network of all the cell types.

### Example

     m = data.frame(cell.1=runif(10,0,2),cell.2=runif(10,0,2),cell.3=runif(10,0,2),
     cell.4=runif(10,0,2),cell.5=runif(10,0,2),cell.6=runif(10,0,2),cell.7=runif(10,0,2))
     rownames(m) = paste("gene", 1:10)
     cluster = c(1,1,1,2,3,3,2)
     inter_network(m,rownames(m),cluster,signal=NULL)

* * *

**intra\_network()**
--------------------

### Description

Computes intracellular networks linked to genes of interest.

### Usage

    intra_network = function(goi,data,genes,cluster,coi,cell.prop=0.2,c.names=NULL,signal=NULL,write=TRUE,plot=TRUE,add.lig=TRUE,species=c("homo sapiens","mus musculus"),connected=FALSE,verbose=TRUE)

### Arguments

`goi`

a vector containing genes of interest (typically one or more receptors)

`data`

a data frame of n rows (genes) and m columns (cells) of read or UMI counts (note : rownames(data)=genes)

`genes`

a character vector of HUGO official gene symbols of length n

`cluster`

a numeric vector of length m

`coi`

name of the cluster of interest

`cell.prop`

a threshold, only the genes expressed in this proportion of the cells of the coi will be taken into account

`c.names`

(optional) cluster names

`signal`

(optional) a list (result of the **cell\_signaling()** function)

`species`

“homo sapiens” or “mus musculus”

`write`

a logical (if TRUE writes graphML and text files for the internal network)

`plot`

a logical

`add.lig`

a logical (if TRUE adds the goi associated ligands from signal to the network)

`connected`

a logical (if TRUE keeps only the genes connected to the goi)

`verbose`

a logical

### Details

`signal` is a list containing the cell-cell interaction tables. It is the result of the **cell\_signaling()** function.

`cell.prop` is set to 0.2 by default to avoid unreadable downstream networks. However if the calculated network too small or non-existent (or too big) the user can try lower (or higher) values.

If the user does not set `c.names`, the clusters will be named from 1 to the maximum number of clusters (cluster 1, cluster 2, …). The user can exploit the `c.names` vector in the list returned by the **cell\_classifier()** function for this purpose. The user can also provide her own cluster names.

`species` must be equal to “homo sapiens” or “mus musculus”. In the case of mouse data, the function converts mouse genes in human orthologs (according to Ensembl) such that the Reactome/KEGG interaction database can be exploited, and finally output genes are converted back to mouse.

If `write` is TRUE, then the function writes four different files. A graphML file in the _cell-signaling_ folder for intercellular interactions between each pair of clusters named “intercell\_network\_Z1\-Z2.graphml”, where Z1 and Z2 are the _c.names_ of the clusters. A graphML file in the _cell-signaling_ folder that contains a compilation of all the intercellular, ligand-receptor interactions named “full-intercellular-network.graphml”. A text and a graphML file in the _networks_ folder containing the intracellular network for each cell cluster named “intracell\_network\_Z.txt” and “intracell\_network\_Z.graphml”, where Z is the _c.names_ of the cluster.

### Value

The function returns a list of tables, one for each element in goi.

### Example

     m = data.frame(cell.1=runif(10,0,2),cell.2=runif(10,0,2),cell.3=runif(10,0,2),
     cell.4=runif(10,0,2),cell.5=runif(10,0,2),cell.6=runif(10,0,2),cell.7=runif(10,0,2))
     rownames(m) = paste("gene", 1:10)
     cluster = c(1,1,1,2,3,3,2)
     inter_network(m,rownames(m),cluster,signal=NULL)

* * *


**visualize()**
---------------

### Description

Creates chord diagrams from the interactions tables.

### Usage

    visualize(inter, show.in = NULL, write.in = NULL, write.out = FALSE, method = "default", limit = 30)

### Arguments

`inter`

a list of data frames result of the **cell\_signaling()** function

`show.in`

a vector of which elements of `inter` must be shown

`write.in`

a vector of which elements of `inter` must be written

`write.out`

a logical

`method`

a string (usually relative to the experiment)

`limit`

a value between 1 and number of interactions

### Details

`show.in` gives the elements of `inter` to be displayed in the plot window.

`write.in` gives the elements of `inter` to be written as pdf files in the _images_ folder.

If `write.out` is TRUE, then the function writes a pdf file with a summary of the all the interactions of `inter` as a chord diagram.

`limit` is the maximum number of interactions displayed on one chord diagram. Raising this limit over 30 may decrease the visibility.

### Value

The function returns images in the plot window of Rstudio and images in the pdf format in the _images_ folder.

### Example

     int.1 = matrix(c("gene 1","gene 1", "gene 2", "gene 3"),ncol=2)
     colnames(int.1) = c("cluster 1","cluster 2" )
     int.2 = matrix(c("gene 1","gene 4","gene 4","gene 2","gene 3","gene 3"),ncol=2)
     colnames(int.2) = c("cluster 1","cluster 3" )
     inter = list(int.1,int.2)
     visualize(inter)
