// Query name from a processed query file: "<query>_processed.h5ad" (scVI) or "<query>_processed.rds" (Seurat).
class QueryName {
    static String fromProcessed(String fileName) {
        return fileName.replaceFirst(/_processed\.(h5ad|rds)$/, '')
    }
}
