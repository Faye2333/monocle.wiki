# Workflow steps at a glance
## Store Data in a CellDataSet Object
### 将数据存储在`CellDataSet`中

```
pd <- new("AnnotatedDataFrame", data = sample_sheet)
fd <- new("AnnotatedDataFrame", data = gene_annotation)
cds <- newCellDataSet(expr_matrix, phenoData = pd, featureData = fd)
```

## Classify cells with known marker genes
### 用已知的marker分类细胞类型
```
cth <- newCellTypeHierarchy()

MYF5_id <- row.names(subset(fData(cds), gene_short_name == "MYF5"))
ANPEP_id <- row.names(subset(fData(cds), gene_short_name == "ANPEP"))

cth <- addCellType(cth, "Myoblast", classify_func =
    function(x) { x[MYF5_id,] >= 1 })
cth <- addCellType(cth, "Fibroblast", classify_func =
    function(x) { x[MYF5_id,] < 1 & x[ANPEP_id,] > 1 } )

cds <- classifyCells(cds, cth, 0.1)
```
## Cluster your cells

```
cds <- clusterCells(cds)
```
## Order cells in pseudotime along a trajectory
### 时序分析

```
disp_table <- dispersionTable(cds)  #disresionTable：计算细胞中基因表达的分散情况
ordering_genes <- subset(disp_table, mean_expression >= 0.1) #排序基因
cds <- setOrderingFilter(cds, ordering_genes) #标记后续对细胞进行分群的基因
cds <- reduceDimension(cds) #降维
cds <- orderCells(cds) #细胞排序
```
## Perform differential expression analysis

```
diff_test_res <- differentialGeneTest(cds,
fullModelFormulaStr = "~Media") #fullModelFormulaStr差异分析用到的公式，比如平均值，比例等
sig_genes <- subset(diff_test_res, qval < 0.1) 
```


