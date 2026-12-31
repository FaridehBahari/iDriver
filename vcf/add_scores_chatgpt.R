
library(data.table)
library(parallel)



annotate_cadd_chunks <- function(
  vcf,
  path_mut_cadd,
  path_save,
  chunk_size = 100000,
  n_cores = 8
) {
  
  vcf$tbix <- paste0(gsub("chr", "", vcf$V1), ":", 
                     vcf$V2,  
                     "-", 
                     vcf$V2,
                     sep = "")
  colnames(vcf) <- c('Chrom', 'Pos', 'ID', "Ref",  "Alt", "tbix")
  
  
  dir.create(path_save, recursive = TRUE, showWarnings = FALSE)
  
  # Make sure the required columns exist
  required_cols <- c("Chrom", "Pos", "ID", "Ref", "Alt", "tbix")
  
  stopifnot(all(required_cols %in% colnames(vcf)))
  
  vcf <- data.table::as.data.table(data.table::copy(vcf))
  
  # Number of chunks
  n_chunks <- ceiling(nrow(vcf) / chunk_size)
  
  cat("Total variants:", format(nrow(vcf), big.mark = ","), "\n")
  cat("Chunk size:", format(chunk_size, big.mark = ","), "\n")
  cat("Total chunks:", n_chunks, "\n")
  
  # Output filenames
  output_files <- file.path(
    path_save,
    sprintf("chunk_%06d.rds", seq_len(n_chunks))
  )
  
  # Identify chunks that have not been processed
  existing <- file.exists(output_files)
  
  chunks_to_process <- which(!existing)
  
  cat("Already completed:", sum(existing), "\n")
  cat("Remaining chunks:", length(chunks_to_process), "\n")
  
  if (length(chunks_to_process) == 0) {
    cat("All chunks have already been annotated!\n")
    return(invisible(output_files))
  }
  
  # Define the annotation function
  process_chunk <- function(i, vcf, path_mut_cadd,
                            path_save, chunk_size, tabix_fun) {
    
    output_file <- file.path(
      path_save,
      sprintf("chunk_%06d.rds", i)
    )
    
    # Double-check in case the output was created meanwhile
    if (file.exists(output_file)) {
      return(paste("Skipped:", i))
    }
    
    tryCatch({
      
      # Extract the corresponding variants
      start <- (i - 1) * chunk_size + 1
      end <- min(i * chunk_size, nrow(vcf))
      
      vcf_chunk <- data.table::copy(vcf[start:end])
      
      # Retrieve CADD scores
      mut_scores <- tabix_fun(
        path_mut_cadd,
        vcf_chunk$tbix
      )
      
      mut_scores <- as.data.table(mut_scores)
      
      # Match CADD scores to the original variants
      if (nrow(mut_scores) > 0) {
        
        setnames(
          mut_scores,
          old = intersect(
            c("Chrom", "Pos", "Ref", "Alt", "RawScore", "PHRED"),
            names(mut_scores)
          ),
          new = intersect(
            c("Chrom", "Pos", "Ref", "Alt", "RawScore", "PHRED"),
            names(mut_scores)
          )
        )
        
        # Ensure compatible column types
        mut_scores[, Chrom := as.character(Chrom)]
        vcf_chunk[, Chrom := as.character(Chrom)]
        
        mut_scores[, Pos := as.integer(Pos)]
        
        # Avoid duplicate CADD records
        mut_scores <- unique(
          mut_scores,
          by = c("Chrom", "Pos", "Ref", "Alt")
        )
        
        # Add original row order
        vcf_chunk[, .row_id := .I]
        
        # Join scores to original variants
        annotated <- merge(
          vcf_chunk,
          mut_scores[, .(
            Chrom, Pos, Ref, Alt, RawScore, PHRED
          )],
          by = c("Chrom", "Pos", "Ref", "Alt"),
          all.x = TRUE,
          sort = FALSE
        )
        
        setorder(annotated, .row_id)
        
        annotated[, .row_id := NULL]
        
      } else {
        
        # No CADD records found
        vcf_chunk[, `:=`(
          RawScore = NA_real_,
          PHRED = NA_real_
        )]
        
        annotated <- vcf_chunk
      }
      
      # Save atomically to avoid incomplete output files
      tmp_file <- paste0(output_file, ".tmp")
      
      saveRDS(annotated, tmp_file)
      
      if (!file.rename(tmp_file, output_file)) {
        stop("Could not rename temporary output file.")
      }
      
      return(paste(
        "Completed:", i,
        "| Variants:", nrow(annotated),
        "| CADD scores:", sum(!is.na(annotated$PHRED))
      ))
      
    }, error = function(e) {
      
      return(paste(
        "ERROR in chunk", i, ":", conditionMessage(e)
      ))
      
    })
  }
  
  # Get the tabix function for parallel workers
  tabix_fun <- tabix.read.table
  
  # Create parallel cluster
  n_cores <- min(n_cores, length(chunks_to_process))
  
  cl <- makeCluster(n_cores)
  
  clusterEvalQ(cl, {
    library(data.table)
    NULL
  })
  on.exit(stopCluster(cl), add = TRUE)
  
  # Export required objects
  clusterExport(
    cl,
    c(
      "process_chunk",
      "vcf",
      "path_mut_cadd",
      "path_save",
      "chunk_size",
      "tabix_fun"
    ),
    envir = environment()
  )
  
  cat("\nStarting parallel annotation using",
      n_cores, "cores...\n\n")
  
  # Process chunks dynamically
  results <- parLapplyLB(
    cl,
    chunks_to_process,
    function(i) {
      process_chunk(
        i,
        vcf,
        path_mut_cadd,
        path_save,
        chunk_size,
        tabix_fun
      )
    }
  )
  
  # Display results
  cat(paste(unlist(results), collapse = "\n"), "\n")
  
  # Final summary
  completed <- sum(file.exists(output_files))
  
  cat("\n-----------------------------\n")
  cat("Total chunks:", n_chunks, "\n")
  cat("Completed chunks:", completed, "\n")
  cat("Remaining chunks:", n_chunks - completed, "\n")
  cat("Output directory:", path_save, "\n")
  cat("-----------------------------\n")
  
  invisible(output_files)
}

annotate_cadd_chunks( vcf,
                      path_mut_cadd,
                      path_save,
                      chunk_size = 100000,
                      n_cores = 20
)


