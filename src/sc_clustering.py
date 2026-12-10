import os
import sys
import pandas as pd
import numpy as np
import scanpy as sc

import cell_context
from filter_io import RESULT_COLUMN, classification_path, drop_artifacts

CLUSTERING_CHUNK_ROWS = 2_000_000

def prepare_anndata(args, row):
    """
    Load classification file and create an AnnData object.
    Aggregates counts by cell barcode (CB) and associated_gene.
    """
    file_acc = row['file_acc']
    sampleID = row['sampleID']
    outputPathPrefix = os.path.join(args.out_dir, file_acc, sampleID)
    class_file = classification_path(outputPathPrefix)

    if not os.path.isfile(class_file):
        print(f"[ERROR] Classification file not found: {class_file}", file=sys.stderr)
        return None

    print(f"**** Loading data for clustering from {class_file}...", file=sys.stdout)
    
    try:
        cols = ['associated_gene', 'CB', RESULT_COLUMN]
        if args.mode == 'isoforms':
            cols.append('FL')

        # Read in pieces and keep only per (cell, gene) sums, so memory follows the
        # matrix size, not the number of reads.
        parts, n_cb_rows, n_novel = [], 0, 0
        for df in pd.read_csv(class_file, sep='\t', usecols=lambda c: c in cols, dtype=str,
                              chunksize=CLUSTERING_CHUNK_ROWS):
            df = drop_artifacts(df)
            df = df[(df['CB'].notna()) & (df['CB'] != '') & (df['CB'] != 'NA')]
            n_cb_rows += len(df)

            # Exclude novel genes — clustering should be based on annotated genes only
            novel_mask = df['associated_gene'].str.startswith('novelGene_', na=False)
            n_novel += int(novel_mask.sum())
            df = df[~novel_mask]
            if df.empty:
                continue

            if args.mode == 'isoforms':
                # CB and FL are comma-separated
                df = df.assign(CB=df['CB'].str.split(','))
                if 'FL' in df.columns:
                    df = df.assign(FL=df['FL'].fillna('1').astype(str).str.split(','))
                    df = df.explode(['CB', 'FL'])
                    df['count'] = pd.to_numeric(df['FL'], errors='coerce').fillna(1)
                else:
                    df = df.explode('CB')
                    df['count'] = 1
            else:
                # Reads mode: each row is a read
                df = df.assign(count=1)
            parts.append(df.groupby(['CB', 'associated_gene'], observed=True)['count'].sum())

        if n_cb_rows == 0:
            print(f"[WARNING] No valid cell barcodes found in {class_file}.", file=sys.stdout)
            return None
        if n_novel > 0:
            unit = 'isoforms' if args.mode == 'isoforms' else 'reads'
            print(f"[INFO] Excluding {n_novel:,} {unit} mapped to novel genes from clustering.", file=sys.stdout)
        if not parts:
            print(f"[WARNING] No reads mapped to annotated genes in {class_file}.", file=sys.stdout)
            return None

        import scipy.sparse as sp

        counts = pd.concat(parts).groupby(level=[0, 1]).sum()
        cbs = pd.Categorical(counts.index.get_level_values(0))
        genes = pd.Categorical(counts.index.get_level_values(1))
        count_matrix = sp.csr_matrix(
            (counts.values, (cbs.codes, genes.codes)),
            shape=(len(cbs.categories), len(genes.categories))
        )

        adata = sc.AnnData(count_matrix)
        adata.obs_names = cbs.categories
        adata.var_names = genes.categories
        adata.var_names_make_unique()

        return adata

    except Exception as e:
        print(f"[ERROR] Failed to prepare AnnData for {file_acc}: {e}", file=sys.stderr)
        return None

def run_clustering_analysis(args, row):
    """
    Run Scanpy clustering pipeline and save results.
    """
    file_acc = row['file_acc']
    sampleID = row['sampleID']
    outputPathPrefix = os.path.join(args.out_dir, file_acc, sampleID)
    clustering_dir = os.path.join(os.path.dirname(outputPathPrefix), "clustering")
    
    if not os.path.exists(clustering_dir):
        os.makedirs(clustering_dir)

    adata = prepare_anndata(args, row)
    
    if adata is None:
        return

    print(f"**** Running clustering analysis for {file_acc}...", file=sys.stdout)
    
    try:
        
        # Normalization
        if args.normalization == 'log1p':
            sc.pp.normalize_total(adata, target_sum=1e4)
            sc.pp.log1p(adata)
        elif args.normalization == 'sqrt':
            adata.X = np.sqrt(adata.X)
        elif args.normalization == 'pearson':
            sc.experimental.pp.normalize_pearson_residuals(adata)

        # Highly Variable Genes
        n_genes = adata.n_vars
        if args.n_top_genes > n_genes:
            print(f"[WARNING] n_top_genes ({args.n_top_genes}) > number of genes ({n_genes}). Using all genes.", file=sys.stdout)
            n_top = n_genes
        else:
            n_top = args.n_top_genes
        sc.pp.highly_variable_genes(adata, n_top_genes=n_top)
        adata = adata[:, adata.var.highly_variable]

        # Scale (safe after HVG subsetting — matrix is now cells × n_top_genes)
        sc.pp.scale(adata, max_value=10)
        
        # PCA
        sc.tl.pca(adata, svd_solver='arpack', n_comps=args.n_pc)
        
        # Neighbors
        sc.pp.neighbors(adata, n_neighbors=args.n_neighbors, n_pcs=args.n_pc)
        
        # UMAP
        sc.tl.umap(adata)
        
        # Clustering
        if args.clustering_method == 'leiden':
            sc.tl.leiden(adata, resolution=args.resolution, flavor="igraph", n_iterations=2, directed=False)
            cluster_col = 'leiden'
        elif args.clustering_method == 'louvain':
            sc.tl.louvain(adata, resolution=args.resolution)
            cluster_col = 'louvain'
        elif args.clustering_method == 'kmeans':
            from sklearn.cluster import KMeans
            # K-means on PCA components
            kmeans = KMeans(n_clusters=args.n_clusters, random_state=0).fit(adata.obsm['X_pca'])
            adata.obs['kmeans'] = kmeans.labels_.astype(str)
            cluster_col = 'kmeans'
        
        # Save results

        umap_coords = pd.DataFrame(adata.obsm['X_umap'], columns=['UMAP_1', 'UMAP_2'], index=adata.obs_names)
        clusters = adata.obs[[cluster_col]].rename(columns={cluster_col: 'Cluster'})
        
        results = pd.concat([clusters, umap_coords], axis=1)
        results.index.name = 'Barcode'
        results = results.reset_index()
        
        out_file = os.path.join(clustering_dir, "umap_results.csv")
        results.to_csv(out_file, index=False)
        print(f"**** Clustering results saved to {out_file}", file=sys.stdout)

        if args.mode == 'isoforms':
            cell_context.refresh(classification_path(outputPathPrefix),
                                 results.set_index('Barcode')['Cluster'].astype(str))
            print(f"**** Cluster columns updated in {classification_path(outputPathPrefix)}",
                  file=sys.stdout)
        
    except Exception as e:
        print(f"[ERROR] Clustering analysis failed for {file_acc}: {e}", file=sys.stderr)
