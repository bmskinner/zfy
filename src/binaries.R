#### Internal functions for checking PATH ####

# Functions relating to running external binaries
#' Test if the given binary name is on the PATH
#'
#' Returns true if the binary is on the PATH, false otherwise
#'
#' @param binary the binary to search for
#'
#' @returns true if the binary is on the PATH, false otherwise
#'
.is.on.PATH <- function(binary) {
  return(Sys.which(binary) != "")
}

#' If the given binary is not on the PATH, stop the script
#'
#' @param binary the binary to test
#'
#' @returns nothing; halts the script if the binary is not found
.stop.if.missing <- function(binary) {
  if (!.is.on.PATH(binary)) stop(paste("Cannot find", binary, "on PATH"))
}

#### Alignment tools ####

#' Run blastn. Requires blastn on your PATH. Run against a local database
#' or NCBI remote server.
#'
#' @param fa.file the sequence(s) to blast
#' @param db the database to blast against
#' @param out.dir the directory to save output files
#' @param ... any other parameters
#' @param remote if TRUE, use NCBI remote server
#' @param outfmt the output format for the BLAST results
#'
#' @returns the blast hits in tabular format
#'
#' @examples
#' \dontrun{
#' blastn("path/to/seqs.fa")
#' blastn("path/to/seqs.fa", db="nr", outfmt=7)
#' }
#' @export
blastn <- function(fa.file, db="nt", out.dir = "aln", ..., remote = TRUE, outfmt = 6){
  .stop.if.missing("blastn")
  
  out.name <- tools::file_path_sans_ext(basename(fa.file))
  out.file <- file.path(out.dir, paste0(out.name, ".out"))
  system2("blastn", paste(
    " -db", db,
    " -query", fa.file,
    " -out", out.file,
    " -outfmt", outfmt,
    ifelse(remote, "-remote", ""),
    ... # any other options
  )
  )
  
  read.csv(out.file)
  
}

#' Generic wrapper for MACSE.
#'
#' Run arbitrary MACSE commands. The subprogram and all options must be
#' specified.
#'
#' @param prog the macse program to run
#' @param log.file the file to redirect stdout and stderr. If "", output will be
#'   sent to the R console
#' @param ... other arguments to macse
#'
#' @examples
#' \dontrun{
#' macse("alignSequences", "-seq /path/to/file.fa",
#'                         "-out_NT /path/to/out.aln")
#' }
#'
#' @export
macse <- function(prog, log.file="", ...) {
  # Here, macse is an alias on the PATH to java -jar /path/to/macse/jar
  # The alias should be created externally.
  .stop.if.missing("macse")
  system2("macse", paste(
    " -prog", prog,
    ... # any other options
  ),
  stdout = log.file, # logs
  stderr = log.file
  )
}

#' Trim non-homologous sequences from an unaligned nucleotide sequence
#'
#' Using MACSE `trimNonHomologousFragments`. Uses default parameters of
#' min_homology_to_keep_seq 0.2, min_trim_in 40 and min_trim_ext 20. Expects
#' 'macse' on the PATH
#'
#' @param fa.file the FASTA file to trim
#' @param out.dir the directory to save the trimmed files. Defaults to 'aln'.
#' @param ... other arguments to macse
#'
#' @returns a list with the trimmed file names for NT and the output stats
#' @export
#'
#' @examples
#' # trim.files <- run.macse.trim.non.homologous.fragments(cds.file)
run.macse.trim.non.homologous.fragments <- function(fa.file, out.dir = "aln", ...) {
  .stop.if.missing("macse")
  filesstrings::create_dir(out.dir)
  out.name <- tools::file_path_sans_ext(basename(fa.file))
  
  nt.out <- file.path(out.dir, paste0(out.name, ".trim.fa"))
  stat.out <- file.path(out.dir, paste0(out.name, ".trim.stats.csv"))
  
  macse(
    prog = "trimNonHomologousFragments",
    log.file = file.path(out.dir, paste0(out.name, ".macse.log")),
    "-seq", fa.file, # input
    "-min_homology_to_keep_seq 0.2", # internal stop codon
    "-min_trim_in 40", # minimum length to internally trim
    "-min_trim_ext 20", # minimum length to externally trim
    "-out_trim_info", stat.out, # generate stat file per site
    "-out_NT", nt.out, # output nt alignment
    ...
  )
  # Return output file names
  list("nt" = nt.out, "stat" = stat.out)
}

#' Run MACSE alingment on an input FASTA file
#'
#' Outputs NT and AA alignment files. Expects 'macse' on the PATH
#'
#' @param fa.file the FASTA file to align
#' @param out.dir the directory to save the alignment files
#' @param ... other arguments to macse
#'
#' @returns a list with the alignment file names for AA and NT
#' @export
#'
#' @examples
#' # macse.align(fa.file = "/path/to/data.fa", out.dir = "/path/to/output/dir/")
#'
macse.align <- function(fa.file, out.dir = "aln", ...) {
  .stop.if.missing("macse")
  filesstrings::create_dir(out.dir)
  out.name <- tools::file_path_sans_ext(basename(fa.file))
  aa.out <- file.path(out.dir, paste0(out.name, ".aa.aln"))
  nt.out <- file.path(out.dir, paste0(out.name, ".nt.aln"))
  
  # Run a codon aware alignment with MACSE
  macse(
    prog = "alignSequences",
    log.file = file.path(out.dir, paste0(out.name, ".macse.log")),
    "-seq", fa.file, # input
    "-out_NT", nt.out, # output nt alignment
    "-out_AA", aa.out, # output aa alignment
    ...
  )
  
  # Return output file names
  list("aa" = aa.out, "nt" = nt.out)
}

#' Clean a nucleotide alignment
#'
#' Uses macse exportAlignment. Expects 'macse' on the PATH. camelCase arguments
#' match those for MACSE exportAlignment.
#'
#' @param nt.aln.file aligned FASTA file containing stop codons and or frameshifts.
#' @param out.dir the directory to save the alignment files
#' @param codonForFinalStop string to replace final stop codon
#' @param codonForInternalStop string to replace internal stop codons
#' @param codonForInternalFS string to replace internal codon-sized frameshifts
#' @param charForRemainingFS string to replace other frameshifts
#' @param ... other arguments to macse
#'
#' @returns a list with the alignment file names for AA, NT and the stats file
#' @export
macse.export <- function(nt.aln.file, out.dir = "aln",
                         codonForFinalStop = "---",
                         codonForInternalStop = "NNN",
                         codonForInternalFS = "---",
                         charForRemainingFS = "-",
                         ...) {
  .stop.if.missing("macse")
  filesstrings::create_dir(out.dir)
  out.name <- tools::file_path_sans_ext(basename(nt.aln.file))
  nt.out <- file.path(out.dir, paste0(out.name, ".nt.clean.aln"))
  aa.out <- file.path(out.dir, paste0(out.name, ".aa.clean.aln"))
  stat.out <- file.path(out.dir, paste0(out.name, ".clean.stat.csv"))
  
  macse(
    prog = "exportAlignment",
    log.file = file.path(out.dir, paste0(out.name, ".macse.log")),
    "-align", nt.aln.file, # input
    "-codonForFinalStop", codonForFinalStop, # remove final stop codon
    "-codonForInternalStop", codonForInternalStop, # internal stop codon
    "-codonForInternalFS", codonForInternalFS, # internal framshift to gap
    "-charForRemainingFS", charForRemainingFS, # other frameshift to gap
    
    "-out_stat_per_seq", stat.out, # generate stat file per site
    "-out_NT", nt.out, # output nt alignment
    "-out_AA", aa.out, # output aa alignment
    ...
  )
  
  # Return output file names
  list("aa" = aa.out, "nt" = nt.out, "stats" = stat.out)
}

#' Run MAFFT on an input FASTA
#'
#' Outputs data/seq.fa to aln/seq.aln
# Uses 6 threads by default. Expects 'mafft' on the PATH.
#'
#' @param fa.file the file of sequences to align
#' @param out.dir   the directory to save the alignment file
#' @param overwrite overwrite existing output files only if TRUE
#' @param ... other arguments to mafft
#'
#' @returns the alignment file name
#' @export
mafft <- function(fa.file, out.dir = "aln", ..., overwrite = FALSE) {
  .stop.if.missing("mafft")
  filesstrings::create_dir(out.dir)
  out.name <- tools::file_path_sans_ext(basename(fa.file))
  aln.file <- file.path(out.dir, paste0(out.name, ".aln"))
  
  if (file.exists(aln.file) & !overwrite) {
    warning("Alignment", aln.file, "exists, not overwriting. Use overwrite = TRUE to force\n")
    return(aln.file)
  }
  
  cat("Executing: mafft", paste(...), fa.file, " > ", aln.file, "\n")
  system2("mafft", paste(
    ...,
    "--thread 6",
    fa.file, " > ", aln.file
  ))
  
  aln.file
}

#' Run muscle
#'
#' Expects 'muscle' on the PATH.
#'
#' @param fa.file the FASTA file to align
#' @param out.dir the directory to output the alignment. Defaults to 'aln'
#' @param super5 if TRUE, use super5 fast alignment for >1000 sequences. Otherwise, use default alignment method
#' @param overwrite overwrite existing output files only if TRUE
#' @param ... other arguments to muscle
#'
#' @returns the path to the alignment file
#' @export
#'
muscle <- function(fa.file, out.dir = "aln", ..., super5 = FALSE, overwrite = FALSE) {
  .stop.if.missing("muscle")
  filesstrings::create_dir(out.dir)
  out.name <- tools::file_path_sans_ext(basename(fa.file))
  aln.file <- file.path(out.dir, paste0(out.name, ".aln"))
  
  if (file.exists(aln.file) & !overwrite) {
    warning("Alignment", aln.file, "exists, not overwriting. Use overwrite = TRUE to force\n")
    return(aln.file)
  }
  
  if(super5){
    system2("muscle", paste(
      "-super5", fa.file,
      "-output", aln.file,
      ...
    ))
  } else {
    system2("muscle", paste(
      "-align", fa.file,
      "-output", aln.file,
      ...
    ))
  }
  
  aln.file
}

#### Tree-building tools ####

#' Run IQTREE2
#'
#' Expects 'iqtree2' on the PATH.
#'
#' @param aln.file the alignment
#' @param threads number of threads for parallel execution
#' @param overwrite overwrite existing output files only if TRUE
#' @param ... other arguments to IQTREE
#'
#' @returns the path to the treefile
#' @export
#'
iqtree2 <- function(aln.file, ..., threads = 6, overwrite = FALSE) {
  .stop.if.missing("iqtree2")
  out.dir <- dirname(aln.file)
  out.name <- tools::file_path_sans_ext(basename(aln.file))
  log.file <- file.path(out.dir, paste0(out.name, ".iqtree.log"))
  tree.file <- paste0(aln.file, ".treefile")
  
  if (file.exists(tree.file) & !overwrite) {
    warning("Tree '", tree.file, "' exists, not overwriting. Use overwrite = TRUE to force")
    return(tree.file)
  }
  
  if(file.exists(tree.file) & overwrite){
    file.remove(tree.file)
  }
  
  system2("iqtree2", paste(
    "-s ", aln.file,
    "-nt", threads, # number of threads
    ...
  ), # any other arguments to iqtree
  stdout = log.file,
  stderr = log.file
  )
  
  # Return file with the tree
  tree.file
}

#' Run IQTREE3
#'
#' Run IQTREE on a given sequence alignment. Expects 'iqtree3' on the PATH. By
#' default, runs with 6 threads. Output files will be created in the same
#' directory as the input alignment file.
#'
#' @param aln.file the alignment
#' @param threads number of threads for parallel execution
#' @param overwrite overwrite existing output files only if TRUE
#' @param ... other arguments to IQTREE
#'
#' @returns the relative path to the treefile e.g. aln/example.treefile
#' @export
#'
#' @examples
#' # tree.file <- iqtree3(aln.file = "example.aln", "-bb 1000")
#'
iqtree3 <- function(aln.file, ..., threads = 6, overwrite = FALSE) {
  .stop.if.missing("iqtree3")
  out.dir <- dirname(aln.file)
  out.name <- tools::file_path_sans_ext(basename(aln.file))
  log.file <- file.path(out.dir, paste0(out.name, ".iqtree.log"))
  tree.file <- paste0(aln.file, ".treefile")
  
  if (file.exists(tree.file) & !overwrite) {
    warning("Tree '", tree.file, "' exists, not overwriting. Use overwrite = TRUE to force")
    return(tree.file)
  }
  
  if(file.exists(tree.file) & overwrite){
    file.remove(tree.file)
  }
  
  params <- paste(
    "-s ", aln.file,
    "-safe", # ignore numerical underflow errors https://github.com/orgs/iqtree/discussions/365
    "-redo", # always overwrite existing files; we catch existing outputs earlier
    "-nt", threads, # number of threads
    ... # any other arguments to iqtree
  )
  cat("Executing: iqtree3", paste(params, collapse = " "), "\n")
  
  system2("iqtree3", params,
          stdout = log.file,
          stderr = log.file
  )
  
  # Return file with the tree
  tree.file
}

#### Functions that expect a Unix environment with conda envs for specific tools ####


#' Run HyPhy MEME (Unix only)
#'
#' Tests the given test and background branches in the tree file. The test
#' branches should be labelled Test. Assumes a conda environment named 'hyphy' is
#' available with the hyphy package installed.
#'
#' @param nex.file the nexus file with the alignment
#' @param tree.file the tree for the alignment, with test branches labelled Test
#' @param overwrite overwrite existing output files only if TRUE
#'
#' @returns the output file path
#' @export
hyphy.meme <- function(nexus.file, tree.file, overwrite = FALSE) {
  json.file <- paste0(tree.file, ".json")
  bash.file <- paste0(tree.file, ".sh")
  
  if (file.exists(json.file) & !overwrite) {
    warning("HyPhy output", json.file, "exists, not overwriting. Use overwrite = TRUE to force\n")
    return(json.file)
  }
  
  # Create control script for MEME. Brio used to write exact text, no extra
  # chars or newlines
  brio::write_file(
    paste0(
      "#!/bin/bash\n",
      "source activate hyphy\n\n",
      "# MEME test for positive selection at individual sites\n",
      "hyphy meme --alignment  ", nexus.file, " --tree ", tree.file,
      " --branches Test --output ", json.file, "\n"
    ),
    bash.file
  )
  system2("bash", bash.file)
  json.file
}

#' Run divvier from within a conda environment
#'
#' Run divvier from within a conda environment (named divvier).Creates a divvied
#' alignment.
#' @param aln.file the alignment to divvy
#' @param overwrite overwrite existing output files only if TRUE
#' @param ... other options to divvier

#' @returns the divvied alignment file path
#' @export
#'
divvier <- function(aln.file, ..., overwrite = FALSE) {
  bash.file <- paste0(aln.file, ".sh")
  out.file <- paste0(aln.file, ".divvy.aln")
  
  if (file.exists(out.file) & !overwrite) {
    warning("Divvier output", out.file, "exists, not overwriting. Use overwrite = TRUE to force\n")
    return(out.file)
  }
  
  brio::write_file(
    paste0(
      "#!/bin/bash\n",
      "source activate divvier\n\n",
      "# Identify phylogenetically informatve sites with indels\n",
      "divvier -divvygap ", paste(...), " ", aln.file, "\n",
      "# Ensure file extension is aln for use in IQTREE\n",
      "mv ", paste0(aln.file, ".divvy.fas"), " ", out.file, "\n"
    ),
    bash.file
  )
  system2("bash", bash.file)
  # Return the divvied file
  out.file
}

# Run pwm_predict on the combined aa fasta file
pwm.predict <- function(fasta.file, out.dir = "aln/pwm"){
  .stop.if.missing("pwm_predict")
  
  out.name <- tools::file_path_sans_ext(fasta.file)
  
  # Path must be absolute for pwm_predict
  # Ensure whatever path is given is converted to absolute via realpath call
  system2("pwm_predict", paste(
    "-l 20", "`realpath", fasta.file, "`"
  ) ) # "-l 20 `realpath fasta/combined.aa.fas`"
  
  # pwm_predict will put outputs in the same dir as the input file. Move them.
  pwm.file <- paste0(out.name, ".pwm")
  filesstrings::move_files(files = pwm.file, #" fasta/combined.aa.pwm"
                           destinations = out.dir,
                           overwrite = TRUE)
  
  # Remove header and split the output PWMs to separate files
  system2("cat", 
          paste0(out.dir, "/", basename(pwm.file), " | grep -v ';' | split -l 5 - ",
                out.dir, "/zf_"))
          
          
#  system2("cat", "aln/pwm/combined.aa.pwm | grep -v ';' | split -l 5 - aln/pwm/zf_")
}
