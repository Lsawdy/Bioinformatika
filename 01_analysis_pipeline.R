## ----------------------------------------------------------------------------------------------------
# Instalasi package
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
if (!requireNamespace("Biostrings", quietly = TRUE))
  BiocManager::install("Biostrings")
if (!requireNamespace("ShortRead", quietly = TRUE))
  BiocManager::install("ShortRead")
if (!requireNamespace("rentrez", quietly = TRUE))
  install.packages("rentrez")
if (!requireNamespace("DESeq2", quietly = TRUE))
  BiocManager::install("DESeq2")
if (!requireNamespace("phyloseq", quietly = TRUE))
  BiocManager::install("phyloseq")
if (!requireNamespace("dada2", quietly = TRUE))
  BiocManager::install("dada2")
if (!requireNamespace("dplyr", quietly = TRUE))
  install.packages("dplyr")
if (!requireNamespace("ggplot2", quietly = TRUE))
  install.packages("ggplot2")
if (!requireNamespace("pheatmap", quietly = TRUE))
  install.packages("pheatmap")
if (!requireNamespace("tidyr", quietly = TRUE))
  install.packages("tidyr")
if (!requireNamespace("knitr", quietly = TRUE))
  install.packages("knitr")
if (!requireNamespace("snow", quietly = TRUE))
  install.packages("snow")
if (!requireNamespace("shiny", quietly = TRUE))
  install.packages("shiny")
if (!requireNamespace("DT", quietly = TRUE))
  install.packages("DT")
if (!requireNamespace("Rqc", quietly = TRUE))
  BiocManager::install("Rqc")

library(Rqc)
if (!requireNamespace("rsconnect", quietly = TRUE))
  install.packages("rsconnect")

# Pemanggilan package
library(rentrez)
library(DESeq2)
library(phyloseq)
library(dada2)
library(Biostrings)
library(ShortRead)
library(dplyr)
library(ggplot2)
library(pheatmap)
library(tidyr)
library(Rqc)
library(rsconnect)
set.seed(123)


## ----------------------------------------------------------------------------------------------------
# Menentukan lokasi folder utama
dir_raw <- "data/raw_fastq"
dir_out <- "output"
dir_fig <- "output/figures"

# Membuat folder penelitian
folder <- c("data", dir_raw, "metadata", "reference", "processed_data",
  dir_out, "scripts", dir_fig, "reports", "app",  "app/data")
for (f in folder) {dir.create( f, showWarnings = FALSE, recursive = TRUE)}

# Menampilkan struktur folder
struktur_folder <- data.frame(Folder = folder,
  Fungsi = c("Menyimpan data penelitian", "Menyimpan data FASTQ mentah", 
             "Menyimpan informasi sampel", "Menyimpan database referensi taksonomi SILVA",
             "Menyimpan hasil preprocessing", "Menyimpan hasil analisis statistik",
             "Menyimpan kode R", "Menyimpan grafik hasil analisis",
             "Menyimpan laporan penelitian", "Menyimpan aplikasi R Shiny",
             "Menyimpan data RDS untuk aplikasi R Shiny"))
knitr::kable(struktur_folder, caption = "Struktur Folder Penelitian")


## ----------------------------------------------------------------------------------------------------
# Nomor akses BioProject
bioproject <- "PRJNA772087"

# Lokasi metadata
metadata_file <- "SraRunTable.csv"

# Lokasi metadata hasil pengambilan otomatis
runinfo_file <- "data/metadata_runinfo.csv"

# Mengatur waktu koneksi
options(timeout = 3600)

# Informasi sumber dataset
sumber_dataset <- data.frame(
  Keterangan = c("BioProject", "Objek penelitian", "Lokasi penelitian",
    "Jenis sequencing", "Kondisi tanah", "Publikasi"),
  Informasi = c(bioproject,
    "Mikrobioma tanah gambut tropis", "Brunei Darussalam", "16S rRNA amplicon sequencing",
    "Burned dan Control", "Bandla et al. (2024)"))
knitr::kable(sumber_dataset, caption = "Informasi Sumber Dataset")


## ----------------------------------------------------------------------------------------------------
# Lokasi metadata
runinfo_file <- "data/metadata_runinfo.csv"

# Mengatur waktu koneksi
options(timeout = 3600)

# Pengambilan metadata NCBI
if (!file.exists(runinfo_file)) {

  search_results <- entrez_search(
    db = "sra",
    term = bioproject,
    retmax = 1000
  )

  stopifnot(
    length(search_results$ids) > 0,
    search_results$count <= length(search_results$ids)
  )

  raw_metadata <- entrez_fetch(
    db = "sra",
    id = search_results$ids,
    rettype = "runinfo",
    retmode = "text"
  )

  metadata <- read.csv(
    text = raw_metadata,
    stringsAsFactors = FALSE
  )

  write.csv(
    metadata,
    runinfo_file,
    row.names = FALSE
  )

} else {

  metadata <- read.csv(
    runinfo_file,
    stringsAsFactors = FALSE
  )

}


## ----------------------------------------------------------------------------------------------------
# Dimensi dataset
dim(metadata)

## ----------------------------------------------------------------------------------------------------
# Nama Variabel
colnames(metadata)

## ----------------------------------------------------------------------------------------------------
# Menampilkan informasi penting metadata
metadata_ringkas <- metadata %>%
  dplyr::select(any_of(c("Run", "Experiment", "BioSample", "Sample Name", "LibraryStrategy",
      "Assay Type", "LibraryLayout", "Model", "spots")))
knitr::kable(head(metadata_ringkas), caption = "Contoh Metadata Penelitian")


## ----------------------------------------------------------------------------------------------------
# Jenis sequencing
if ("LibraryStrategy" %in% names(metadata)) {table(metadata$LibraryStrategy)
} else { table(metadata$`Assay Type`)}

# Platform sequencing
if ("Platform" %in% names(metadata)) {print(table(metadata$Platform))}

# Instrumen sequencing
if ("Model" %in% names(metadata)) {print(table(metadata$Model))}

# Jenis organisme
if ("ScientificName" %in% names(metadata)) {print(table(metadata$ScientificName))}


## ----------------------------------------------------------------------------------------------------
# Jumlah sequencing run
jumlah_run <- length(unique(metadata$Run))

# Jumlah eksperimen
jumlah_experiment <- if ("Experiment" %in% names(metadata)) {
  length(unique(metadata$Experiment))} else {NA_integer_}

# Jumlah sampel biologis
jumlah_biosample <- if ("BioSample" %in% names(metadata)) { length(unique(metadata$BioSample))
} else if ("SampleName" %in% names(metadata)) {length(unique(metadata$SampleName))} else {
  length(unique(metadata$`Sample Name`))}
ringkasan_dataset <- data.frame(Keterangan = c("Sequencing Run", "SRA Experiment", 
                                               "Sampel Biologis"),
  Jumlah = c(jumlah_run, jumlah_experiment, jumlah_biosample))
knitr::kable(ringkasan_dataset, caption = "Ringkasan Dataset")


## ----------------------------------------------------------------------------------------------------
# Nomor eksperimen amplicon yang digunakan
srx_ids <- paste0("SRX", 12658941:12658964)

# Seleksi dataset berdasarkan format metadata
if ("LibraryStrategy" %in% names(metadata)) {
  run_amp <- metadata %>%
    dplyr::filter(LibraryStrategy == "AMPLICON", LibraryLayout == "PAIRED",
      Experiment %in% srx_ids)
  stopifnot(nrow(run_amp) == 24, setequal(run_amp$Experiment, srx_ids))
  metadata_terpilih <- run_amp} else {
  metadata_terpilih <- metadata %>%
    dplyr::filter(`Assay Type` == "AMPLICON")
  if ("Experiment" %in% names(metadata_terpilih)) {metadata_terpilih <- metadata_terpilih %>%
      dplyr::filter(Experiment %in% srx_ids)}}
stopifnot(nrow(metadata_terpilih) == 24, !anyDuplicated(metadata_terpilih$Run))
cat("Jumlah dataset terpilih:", nrow(metadata_terpilih))


## ----------------------------------------------------------------------------------------------------
informasi_dataset <- metadata_terpilih %>%
  dplyr::select(any_of(c("Run", "Experiment",  "BioSample", "SampleName", "LibraryStrategy",
      "Assay Type", "LibraryLayout", "Model", "spots", "bases", "size_MB")))
knitr::kable(informasi_dataset, caption = "Informasi Dataset Terpilih")


## ----------------------------------------------------------------------------------------------------
# Menyesuaikan struktur metadata
if ("SampleName" %in% names(metadata_terpilih)) {

  # Menyeragamkan nama sampel
  sample_id <- gsub("_", "-", metadata_terpilih$SampleName)

  # Pemeriksaan format nama sampel
  stopifnot(all(grepl("^[BC]-[APB]-[1-4]$", sample_id)))

  # Menentukan kondisi kebakaran
  kondisi <- ifelse(grepl("^B-", sample_id), "Yes", "No")

  # Menentukan kedalaman
  kedalaman <- dplyr::case_when(grepl("^[BC]-A-", sample_id) ~ "0-5 cm",
                                grepl("^[BC]-P-", sample_id) ~ "35-40 cm",
                                grepl("^[BC]-B-", sample_id) ~ "95-100 cm", TRUE ~ NA_character_)

  # Membentuk metadata dengan format seragam
  meta_amp <- data.frame(Run = metadata_terpilih$Run, 
                         `Assay Type` = metadata_terpilih$LibraryStrategy,
                         `Sample Name` = sample_id, fire = kondisi, Depth = kedalaman, check.names = FALSE)
} else {meta_amp <- metadata_terpilih}

# Pemeriksaan struktur metadata
stopifnot(all(c("Run", "Assay Type", "Sample Name", "fire", "Depth")
              %in% names(meta_amp)))

stopifnot(!anyNA(meta_amp$fire), all(meta_amp$fire %in% c("Yes", "No")), !anyNA(meta_amp$Depth),
  all(meta_amp$Depth %in% 
        c("0-5 cm", "35-40 cm", "95-100 cm")))

# Membentuk metadata final
meta <- meta_amp %>%
  dplyr::transmute(Run = Run, Sample = gsub("_", "-", `Sample Name`),
    Fire = factor(ifelse(fire == "Yes", "Burned", "Control"), levels = c("Control", "Burned")),
    Depth = factor(Depth, levels = c("0-5 cm", "35-40 cm", "95-100 cm"),
      labels = c("0_5", "35_40", "95_100"))) %>%
  as.data.frame()

# Nomor SRR sebagai identitas sampel
rownames(meta) <- meta$Run

knitr::kable(meta, row.names = FALSE, caption = "Pengelompokan Kondisi dan Kedalaman Sampel")


## ----------------------------------------------------------------------------------------------------
# Distribusi kondisi dan kedalaman
tab_desain <- table(meta$Fire, meta$Depth)
knitr::kable(addmargins(tab_desain), caption = "Distribusi Sampel Penelitian")

## ----------------------------------------------------------------------------------------------------
# Warna kondisi
warna_kondisi <- c("Control" = "#2C7BB6", "Burned" = "#D7191C")

# Grafik distribusi sampel
grafik_distribusi <- ggplot(meta, aes(x = Depth, fill = Fire)) + geom_bar(
  position = position_dodge(0.8), width = 0.7) +
  geom_text(stat = "count", aes(label = after_stat(count)), position = position_dodge(0.8),
    vjust = -0.5) + scale_fill_manual(values = warna_kondisi) +
  scale_x_discrete(labels = c("0_5" = "0-5 cm", "35_40" = "35-40 cm", "95_100" = "95-100 cm")
  ) + scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  labs(title = "Distribusi Sampel Tanah Gambut", x = "Kedalaman", y = "Jumlah Sampel",
    fill = "Kondisi") + theme_minimal()
grafik_distribusi
ggsave(file.path(dir_fig, "Distribusi_Sampel.png"), grafik_distribusi, width = 8,height = 5, dpi = 300)


## ----------------------------------------------------------------------------------------------------
# Pemeriksaan kelengkapan metadata
stopifnot(nrow(meta) == 24, !anyNA(meta$Run), !anyDuplicated(meta$Run)
          , !anyDuplicated(meta$Sample), !anyNA(meta$Fire), !anyNA(meta$Depth), 
          all(tab_desain == 4))

# Menyimpan metadata final
write.csv(meta, file.path("data", "metadata_analisis.csv"), row.names = FALSE)

# Menyimpan nomor SRR
writeLines(meta$Run, "data/SRR_Acc_List.txt")


## ----------------------------------------------------------------------------------------------------
# Alamat API ENA
ena_url <- paste0(
  "https://www.ebi.ac.uk/ena/portal/api/filereport?",
  "accession=", bioproject,
  "&result=read_run",
  "&fields=run_accession,fastq_ftp,fastq_md5",
  "&format=tsv&limit=0")

# Lokasi penyimpanan informasi ENA
ena_file <- file.path("data", "ENA_PRJNA772087.tsv")

# Mengambil informasi FASTQ
if (file.exists(ena_file)) {
  ena <- read.delim(ena_file, stringsAsFactors = FALSE)
} else { ena <- read.delim(ena_url, stringsAsFactors = FALSE)
  cat("Informasi ENA berhasil diunduh.\n")}

# Pemeriksaan kolom
stopifnot(all(c("run_accession", "fastq_ftp", "fastq_md5") %in% names(ena)))


## ----------------------------------------------------------------------------------------------------
# Fungsi pengunduhan file
unduh_aman <- function(url_tanpa_skema, tujuan, md5_benar, maks_coba = 5) {

  # Memeriksa file yang sudah tersedia
  if (file.exists(tujuan)) {
    if (isTRUE(unname(tools::md5sum(tujuan)) == md5_benar)) {
      return(TRUE)}}

  # File sementara
  tmp <- paste0(tujuan, ".part")

  # Percobaan pengunduhan
  for (k in seq_len(maks_coba)) {unlink(tmp)
    skema <- ifelse(k %% 2 == 1, "https://", "ftp://")
    ok <- tryCatch({
      status <- download.file(paste0(skema, url_tanpa_skema), tmp, mode = "wb", quiet = TRUE,
        method = "libcurl")
      isTRUE(status == 0)}, error = function(e) {
      FALSE}, warning = function(w) {
      FALSE})

    # Pemeriksaan checksum
    if (ok &&
      file.exists(tmp) &&
      isTRUE(unname(tools::md5sum(tmp)) == md5_benar)) {
      unlink(tujuan)
      if (file.rename(tmp, tujuan)) {return(TRUE)}}
    unlink(tmp)
    if (k < maks_coba) {Sys.sleep(5)}}
  FALSE}

## ----------------------------------------------------------------------------------------------------
# Menyiapkan daftar file gagal
gagal <- character()

# Mengunduh FASTQ setiap sampel
for (i in seq_len(nrow(ena))) {urls <- strsplit(ena$fastq_ftp[i], ";")[[1]]
  md5s <- strsplit(ena$fastq_md5[i], ";")[[1]]
  stopifnot(length(urls) == 2, length(md5s) == 2)
  for (j in 1:2) {tujuan <- file.path(dir_raw, basename(urls[j]))
    if (!unduh_aman(urls[j], tujuan, md5s[j])) {gagal <- c(gagal, basename(urls[j]))}}}

# Pemeriksaan pengunduhan
if (length(gagal) > 0) {print(gagal)
  stop("Unduhan belum lengkap. Jalankan kembali bagian pengunduhan.")}
cat("Seluruh file FASTQ lolos pemeriksaan MD5.\n")


## ----------------------------------------------------------------------------------------------------
# Lokasi file forward
fnFs <- file.path(dir_raw, paste0(sort(meta$Run), "_1.fastq.gz"))

# Lokasi file reverse
fnRs <- file.path(dir_raw, paste0(sort(meta$Run), "_2.fastq.gz"))

# Identitas sampel
sample.names <- sub("_1\\.fastq\\.gz$", "", basename(fnFs))

# Memeriksa pasangan FASTQ
stopifnot(identical(sample.names, sub("_2\\.fastq\\.gz$", "", basename(fnRs))),
  setequal(sample.names, meta$Run), length(sample.names) == 24, all(file.exists(fnFs)),
  all(file.exists(fnRs)))

# Menyesuaikan urutan metadata
meta <- meta[sample.names, , drop = FALSE]
names(fnFs) <- sample.names
names(fnRs) <- sample.names

cat("Jumlah forward(R1):", length(fnFs), "\n")
cat("Jumlah reverse(R2):", length(fnRs), "\n")
cat("Total FASTQ:", length(fnFs) + length(fnRs))


## ----------------------------------------------------------------------------------------------------
# Fungsi pemeriksaan kualitas reads
cek_kualitas <- function(f) {streamer <- FastqStreamer(f, n = 2000)
  on.exit(close(streamer))
  fq <- yield(streamer)
  q <- as(quality(fq), "matrix")
  nilai <- sort(unique(as.vector(q[!is.na(q)])))
  data.frame(file = basename(f), arah = ifelse(grepl("_1\\.fastq", f), "R1", "R2"),
    n_nilai_Q = length(nilai), nilai_Q = paste(nilai, collapse = ", "),
    Q_rata2 = round(mean(q, na.rm = TRUE), 1))}

# Pemeriksaan seluruh FASTQ
qc_tab <- do.call(rbind, lapply(c(fnFs, fnRs), cek_kualitas))
rownames(qc_tab) <- NULL
knitr::kable(qc_tab, caption = "Pemeriksaan Kualitas Reads")
write.csv(qc_tab, file.path(dir_out, "quality_check.csv"), row.names = FALSE)


## ----------------------------------------------------------------------------------------------------
cek_panjang <- function(f) {

  streamer <- FastqStreamer(f, n = 2000)
  on.exit(close(streamer))

  fq <- yield(streamer)

  panjang <- width(sread(fq))

  data.frame(
    File = basename(f),
    Minimum = min(panjang),
    Median = median(panjang),
    Maximum = max(panjang)
  )

}

panjang_reads <- do.call(
  rbind,
  lapply(c(fnFs, fnRs), cek_panjang)
)

knitr::kable(
  panjang_reads,
  row.names = FALSE,
  caption = "Panjang Reads Sebelum Trimming"
)


## ----------------------------------------------------------------------------------------------------
# Sekuens primer
PRIMER_F <- "GTGYCAGCMGCCGCGGTAA"
PRIMER_R <- "CCGYCAATTYMTTTRAGTTT"

# Fungsi pemeriksaan primer
frac_primer <- function(f, primer) {streamer <- FastqStreamer(f, n = 2000)
  on.exit(close(streamer))
  rd <- sread(yield(streamer))
  rd <- rd[width(rd) >= nchar(primer)]
  if (length(rd) == 0) {return(NA_real_)}
  pre <- subseq(rd, start = 1, width = nchar(primer))
  mean(vcountPattern(DNAString(primer), pre, max.mismatch = 1, fixed = FALSE) > 0)}

# Pemeriksaan primer seluruh sampel
tab_primer <- data.frame(sampel = sample.names, R1_berprimer_pct = round(100 * unname(
      sapply(fnFs, frac_primer, primer = PRIMER_F)), 1),
  R2_berprimer_pct = round(100 * unname(sapply(fnRs, frac_primer, primer = PRIMER_R)), 1))
knitr::kable(tab_primer, caption = "Pemeriksaan Primer")

## ----------------------------------------------------------------------------------------------------
summary(tab_primer[, -1])

## ----------------------------------------------------------------------------------------------------
# Memastikan primer ditemukan pada sebagian besar reads
stopifnot(!anyNA(tab_primer$R1_berprimer_pct), !anyNA(tab_primer$R2_berprimer_pct),
  all(tab_primer$R1_berprimer_pct >= 80, tab_primer$R2_berprimer_pct >= 80))
write.csv(tab_primer, file.path(dir_out, "primer_check.csv"), row.names = FALSE)


## ----------------------------------------------------------------------------------------------------
# Posisi pemotongan forward dan reverse
TRUNC_F <- 250
TRUNC_R <- 200

# Pemotongan primer
TRIM_LEFT <- c(nchar(PRIMER_F), nchar(PRIMER_R))

# Pengaturan multithreading
MT <- .Platform$OS.type != "windows"

# Nama folder berdasarkan pengaturan filtering
filter_tag <- paste0("F", TRUNC_F, "_R", TRUNC_R, "_L", paste(TRIM_LEFT, collapse = "-"))
dir_filt <- file.path("data", paste0("filtered_", filter_tag))
dir.create(dir_filt, showWarnings = FALSE, recursive = TRUE)

# Lokasi file hasil filtering
filtFs <- file.path(dir_filt, paste0(sample.names, "_F_filt.fastq.gz"))
filtRs <- file.path(dir_filt, paste0(sample.names, "_R_filt.fastq.gz"))
names(filtFs) <- sample.names
names(filtRs) <- sample.names

# Lokasi hasil filtering
f_out <- file.path(dir_filt, "filter_out.rds")

# Menggunakan hasil yang sudah tersedia
if (file.exists(f_out) &&
  all(file.exists(filtFs)) &&
  all(file.exists(filtRs))) {out <- readRDS(f_out)} else {

  # Filtering dan trimming
  out <- filterAndTrim(fnFs, filtFs, fnRs, filtRs, truncLen = c(TRUNC_F, TRUNC_R),
                       trimLeft = TRIM_LEFT, maxN = 0, maxEE = c(2, 2), truncQ = 2,
                       rm.phix = TRUE, compress = TRUE, multithread = MT)
  rownames(out) <- sample.names
  saveRDS(out, f_out)}

# Pemeriksaan hasil filtering
stopifnot(nrow(out) == 24, setequal(rownames(out), sample.names), all(out[, "reads.out"] > 0),
  all(file.exists(filtFs)), all(file.exists(filtRs)))
out <- out[sample.names, , drop = FALSE]
knitr::kable(out, caption = "Hasil Filtering dan Trimming")

## ----------------------------------------------------------------------------------------------------
# Jumlah reads awal
sum(out[, "reads.in"])

# Jumlah reads setelah filtering
sum(out[, "reads.out"])

# Persentase reads yang dipertahankan
round(100 * sum(out[, "reads.out"]) /sum(out[, "reads.in"]), 2)

## ----------------------------------------------------------------------------------------------------
# Ringkasan retensi setiap sampel
summary(out[, "reads.out"] /out[, "reads.in"])


## ----------------------------------------------------------------------------------------------------
qc_filtered <- do.call(rbind, lapply(c(filtFs, filtRs), cek_kualitas))

# Identitas arah reads
qc_filtered$arah <- c(rep("R1", length(filtFs)), rep("R2", length(filtRs)))
rownames(qc_filtered) <- NULL

# Ringkasan kualitas
knitr::kable(qc_filtered, caption = "Kualitas Reads Setelah Filtering")
write.csv(qc_filtered, file.path(dir_out, "quality_check_filtered.csv"), row.names = FALSE)


## ----------------------------------------------------------------------------------------------------
# Fungsi pengujian learnErrors
uji_error <- function(files) {
  tryCatch({hasil <- learnErrors(head(files, 3), nbases = 1e9, multithread = FALSE, 
                                 verbose = FALSE)
    if (is.null(hasil) ||
      any(!is.finite(hasil))) {stop("Matriks galat tidak valid.")}
    list(berhasil = TRUE, model = hasil, pesan = "BERHASIL")}, error = function(e) {
    list(berhasil = FALSE, model = NULL, pesan = paste("GAGAL:", conditionMessage(e)))})}

# Pengujian forward dan reverse
uji_F <- uji_error(filtFs)
uji_R <- uji_error(filtRs)

# Ringkasan pengujian
hasil_uji <- data.frame(Arah = c("Forward", "Reverse"), Jumlah_file = c(length(head(filtFs, 3)),
                                                                        length(head(filtRs, 3))),
  Berhasil = c(uji_F$berhasil, uji_R$berhasil), Keterangan = c(uji_F$pesan, uji_R$pesan))
hasil_uji
write.csv(hasil_uji, file.path(dir_out, "uji_learnerrors.csv"), row.names = FALSE)


## ----------------------------------------------------------------------------------------------------
# Skala probabilitas kesalahan
ERR_SCALE <- 1

# Fungsi pembentukan model galat nominal
make_fixed_err <- function(scale = 1, nQ = 42) {nt <- c("A", "C", "G", "T")
  rn <- as.vector(t(outer(nt, nt, paste, sep = "2")))
  q <- 0:(nQ - 1)
  e_total <- pmin(10^(-q / 10) * scale, 0.75)
  err <- matrix(0, nrow = 16, ncol = nQ, dimnames = list(rn, q))
  for (r in seq_along(rn)) {sama <- substr(rn[r], 1, 1) == substr(rn[r], 3, 3)
    err[r, ] <- if (sama) {1 - e_total} else {e_total / 3}}
  err}

# Membentuk model galat
err_fixed <- make_fixed_err(ERR_SCALE)

## ----------------------------------------------------------------------------------------------------
# Validasi model galat
stopifnot(all(dim(err_fixed) == c(16, 42)), all(is.finite(err_fixed)), 
          all(err_fixed > 0 & err_fixed < 1))

# Memastikan probabilitas berjumlah satu
for (basa in c("A", "C", "G", "T")) {idx <- substr(rownames(err_fixed), 1, 1) == basa
  stopifnot(all(abs(colSums(err_fixed[idx, , drop = FALSE]) - 1) < 1e-10))}

# Contoh probabilitas pada Q3 dan Q30
round(err_fixed[c("A2A", "A2C"), c("3", "30")], 5)


## ----------------------------------------------------------------------------------------------------
# Lokasi cache berdasarkan pengaturan analisis
tag <- paste0(filter_tag, "_E", ERR_SCALE)
dir_cache <- file.path(dir_out, paste0("cache_", tag))
dir.create(dir_cache, showWarnings = FALSE, recursive = TRUE)

# Fungsi penyimpanan hasil komputasi
cache <- function(nama, expr) {f <- file.path(dir_cache, paste0(nama, ".rds"))
  if (file.exists(f)) {return(readRDS(f))}
  hasil <- expr
  saveRDS(hasil, f)
  hasil}


## ----------------------------------------------------------------------------------------------------
# Denoising forward
dadaFs <- cache("dadaFs", dada(filtFs, err = err_fixed, multithread = MT))

# Denoising reverse
dadaRs <- cache("dadaRs", dada(filtRs, err = err_fixed, multithread = MT))

# Identitas sampel
names(dadaFs) <- sample.names
names(dadaRs) <- sample.names

# Penggabungan Paired-end Reads
mergers <- cache("mergers", mergePairs(dadaFs, filtFs, dadaRs, filtRs, verbose = FALSE))
names(mergers) <- sample.names


## ----------------------------------------------------------------------------------------------------
# Membentuk ASV Count Table
seqtab <- makeSequenceTable(mergers)

# Menyesuaikan urutan sampel
seqtab <- seqtab[sample.names,
  , drop = FALSE]

# Pemeriksaan dimensi
dim(seqtab)

# Pemeriksaan distribusi panjang
len_tab <- table(nchar(getSequences(seqtab)))
len_tab

stopifnot(nrow(seqtab) == 24, ncol(seqtab) > 0, all(rowSums(seqtab) > 0))


## ----------------------------------------------------------------------------------------------------
# Panjang sekuens paling umum
mode_len <- as.integer(names(len_tab)[which.max(len_tab)])

# Seleksi panjang sekuens
keep_len <- nchar(colnames(seqtab)) >= mode_len - 15 &
  nchar(colnames(seqtab)) <= mode_len + 15

# Tabel hasil filtering panjang
seqtab2 <- seqtab[, keep_len, drop = FALSE]
cat("Panjang modus:", mode_len, "\n")
cat("ASV sebelum filtering panjang:", ncol(seqtab), "\n")
cat("ASV setelah filtering panjang:", ncol(seqtab2), "\n")
stopifnot(ncol(seqtab2) > 0, all(rowSums(seqtab2) > 0))


## ----------------------------------------------------------------------------------------------------
# Menghapus chimera
seqtab.nochim <- cache("seqtab_nochim", removeBimeraDenovo(seqtab2, method = "consensus",
    multithread = MT, verbose = FALSE))

# Pemeriksaan hasil
stopifnot(ncol(seqtab.nochim) > 0, all(rowSums(seqtab.nochim) > 0))

# Persentase reads yang dipertahankan
pct_chim <- 100 * sum(seqtab.nochim) / sum(seqtab2)
cat("ASV sebelum penghapusan chimera:", ncol(seqtab2), "\n")
cat("ASV setelah penghapusan chimera:", ncol(seqtab.nochim), "\n")
cat("Reads dipertahankan:", round(pct_chim, 1), "%\n")


## ----------------------------------------------------------------------------------------------------
# Fungsi menghitung jumlah reads
getN <- function(x) {sum(getUniques(x))}

# Pelacakan reads
track <- data.frame(input = out[sample.names, "reads.in"], 
                    filtered = out[sample.names, "reads.out"], 
                    denoisedF = sapply(dadaFs[sample.names], getN),
                    denoisedR = sapply(dadaRs[sample.names], getN),
                    merged = sapply(mergers[sample.names], getN),
                    length_filtered = rowSums(seqtab2)[sample.names],
                    nonchim = rowSums(seqtab.nochim)[sample.names])

# Persentase filtering
track$pct_filter <- round(100 * track$filtered / track$input, 1)

# Tingkat penggabungan
track$merge_rate <- round(100 * track$merged / pmin(track$denoisedF, track$denoisedR), 1)

# Persentase filtering panjang
track$pct_length <- round(100 * track$length_filtered / track$merged, 1)

# Persentase setelah penghapusan chimera
track$pct_nonchim <- round(100 * track$nonchim / track$length_filtered, 1)

# Persentase akhir
track$pct_final <- round(100 * track$nonchim / track$input, 1)
knitr::kable(track, caption = "Hasil Preprocessing Reads")
write.csv(track, file.path(dir_out, "read_tracking.csv"))

## ----------------------------------------------------------------------------------------------------
# Ringkasan tingkat penggabungan
cat("Median tingkat penggabungan:", median(track$merge_rate, na.rm = TRUE), "%\n")


## ----------------------------------------------------------------------------------------------------
# Lokasi database SILVA
silva_file <- "data/silva_nr99_v138.1_train_set.fa.gz"

# Alamat pengunduhan
silva_url <- paste0("https://zenodo.org/record/4587955/files/",
  "silva_nr99_v138.1_train_set.fa.gz")

# Mengunduh database jika belum tersedia
if (!file.exists(silva_file)) {

  download.file(
    silva_url,
    silva_file,
    mode = "wb",
    method = "libcurl")}
stopifnot(file.exists(silva_file), file.info(silva_file)$size > 0)
# Identifikasi taksonomi
taxa <- cache("taxa", assignTaxonomy(seqtab.nochim, silva_file, multithread = MT, tryRC = TRUE))

# Pemeriksaan kesesuaian ASV
stopifnot(identical(rownames(taxa), colnames(seqtab.nochim)))

# Contoh hasil
knitr::kable(head(taxa), row.names = FALSE, caption = "Identifikasi Taksonomi")

## ----------------------------------------------------------------------------------------------------
# Dimensi tabel taksonomi
dim(taxa)


## ----------------------------------------------------------------------------------------------------
# Mengambil sekuens ASV
seqs <- colnames(seqtab.nochim)

# Membuat identitas ASV
asv_ids <- sprintf("ASV%04d", seq_along(seqs))
names(seqs) <- asv_ids

# Menyimpan sekuens asli
saveRDS(seqs, file.path(dir_out, "asv_sequences.rds"))

# Memberikan nama pada ASV Count Table
seqtab_asv <- seqtab.nochim
colnames(seqtab_asv) <- asv_ids

# Memberikan nama pada tabel taksonomi
taxa_asv <- taxa
rownames(taxa_asv) <- asv_ids

# Membentuk objek phyloseq
ps <- phyloseq(otu_table(seqtab_asv, taxa_are_rows = FALSE),
               sample_data(meta[rownames(seqtab_asv), , drop = FALSE]), tax_table(taxa_asv))
ps


## ----------------------------------------------------------------------------------------------------
# Mempertahankan Bacteria dan Archaea
ps_clean <- subset_taxa(ps, Kingdom %in% c("Bacteria", "Archaea") &
    (is.na(Order) | Order != "Chloroplast") & (is.na(Family) | Family != "Mitochondria"))
# Menghapus ASV dengan total count nol
ps_clean <- prune_taxa(taxa_sums(ps_clean) > 0, ps_clean)
# Pemeriksaan data
stopifnot(nsamples(ps_clean) == 24, ntaxa(ps_clean) > 0, all(sample_sums(ps_clean) > 0))
# Ringkasan hasil
audit_preprocessing <- data.frame(
  Tahap = c("ASV sebelum filtering taksonomi", "ASV setelah filtering taksonomi"), 
  Jumlah_ASV = c(ntaxa(ps), ntaxa(ps_clean)))
knitr::kable(audit_preprocessing, caption = "Ringkasan Filtering Taksonomi")

## ----------------------------------------------------------------------------------------------------
# Ringkasan sequencing depth
summary(sample_sums(ps_clean))


## ----------------------------------------------------------------------------------------------------
# Tingkatan taksonomi
ranks <- c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus")

# Matriks taksonomi
tax_mat <- as(tax_table(ps_clean), "matrix")[, ranks]

# Tingkatan taksonomi terdalam
deep <- apply(tax_mat, 1, function(x) {max(which(!is.na(x)))})

# Nama taksonomi terdalam
nama_dalam <- tax_mat[cbind(seq_len(nrow(tax_mat)), deep)]

# Tabel taksonomi
tax_all <- data.frame(ASV = rownames(tax_mat), tax_mat, stringsAsFactors = FALSE,
                      row.names = rownames(tax_mat))
tax_all$Rank <- ranks[deep]
tax_all$RankNo <- deep
tax_all$Nama <- ifelse(deep == 6, nama_dalam, paste0("uncl. ", nama_dalam, " (", ranks[deep],")"))

# Label untuk visualisasi
tax_all$Label <- paste0(tax_all$Nama, " [", tax_all$ASV, "]")

# Identitas garis keturunan taksonomi
tax_all$Key <- vapply(seq_len(nrow(tax_mat)), function(i) {paste(tax_mat[i, 1:deep[i]], 
                                                                 collapse = ";")}, character(1))
knitr::kable(head(tax_all[, c("ASV", "Phylum", "Class", "Family", "Genus", "Rank", "Nama")]), row.names = FALSE, caption = "Identitas Taksonomi ASV")

## ----------------------------------------------------------------------------------------------------
# Ringkasan tingkatan taksonomi
table(tax_all$Rank)


## ----------------------------------------------------------------------------------------------------
saveRDS(ps_clean, file.path(dir_out, "ps_clean.rds"))
write.csv(tax_all, file.path(dir_out, "taxonomy_ASV.csv"), row.names = FALSE)
# Ringkasan data akhir
ringkasan_phyloseq <- data.frame(Keterangan = c("Jumlah Sampel", "Jumlah ASV", "Total Reads"),
  Jumlah = c(nsamples(ps_clean), ntaxa(ps_clean), sum(sample_sums(ps_clean))))
knitr::kable(ringkasan_phyloseq, caption = "Ringkasan Data Mikrobioma")


## ----------------------------------------------------------------------------------------------------
# Mengambil matriks cacah ASV
cts <- as(otu_table(ps_clean), "matrix")

# Memastikan ASV sebagai baris
if (!taxa_are_rows(ps_clean)) {cts <- t(cts)}

# Contoh data cacah
knitr::kable(head(cts[, 1:6]), caption = "ASV Count Table")

## ----------------------------------------------------------------------------------------------------
# Dimensi matriks cacah
dim(cts)


## ----------------------------------------------------------------------------------------------------
# Missing value
sum(is.na(cts))

# Nilai negatif
sum(cts < 0)

# Jumlah nilai nol
sum(cts == 0)

# Persentase nilai nol
round(mean(cts == 0) * 100, 2)

# Pemeriksaan bilangan bulat
all(cts == floor(cts))

# Validasi data
stopifnot(all(is.finite(cts)), all(cts >= 0), all(cts == floor(cts)))


## ----------------------------------------------------------------------------------------------------
set.seed(123)

# Simulasi Poisson
pois_counts <- rpois(
  n = 500,
  lambda = 30
)

# Simulasi Binomial Negatif
nb_counts <- rnbinom(
  n = 500,
  mu = 30,
  size = 1 / 0.8
)

# Perbandingan distribusi
perbandingan <- data.frame(
  Distribusi = c(
    "Poisson",
    "Binomial Negatif"
  ),
  Mean = c(
    mean(pois_counts),
    mean(nb_counts)
  ),
  Variance = c(
    var(pois_counts),
    var(nb_counts)
  )
)

perbandingan$Rasio <-
  perbandingan$Variance /
  perbandingan$Mean

knitr::kable(
  perbandingan,
  digits = 3,
  caption = "Perbandingan Poisson dan Binomial Negatif"
)

## ----------------------------------------------------------------------------------------------------
# Menghitung mean dan variance
mean_variance <- data.frame(ASV = rownames(cts), Mean = rowMeans(cts), Variance = apply(cts, 1,
    var))

# Rasio variance terhadap mean
mean_variance$Rasio <- with(mean_variance, Variance / Mean)

# Pemeriksaan overdispersion
mean_variance$Overdispersion <- ifelse(mean_variance$Variance > mean_variance$Mean,"Ya", "Tidak")
knitr::kable(head(mean_variance, 10), digits = 3, row.names = FALSE, 
             caption = "Hubungan Mean dan Variance")

## ----------------------------------------------------------------------------------------------------
# Visualisasi mean dan variance
grafik_mv <- mean_variance %>%
  dplyr::filter(Mean > 0, Variance > 0) %>%
  ggplot(aes(x = Mean, y = Variance, color = Overdispersion)) + 
  geom_point(alpha = 0.6, size = 1.5) + geom_abline(slope = 1, intercept = 0,
                                                    linetype = "dashed") +
  scale_x_log10() + scale_y_log10() +
  labs(title = "Hubungan Mean dan Variance", x = "Mean Count", y = "Variance Count") + 
  theme_minimal()
grafik_mv
ggsave(file.path(dir_fig, "Mean_Variance.png"), grafik_mv, width = 8, height = 5, dpi = 300)


## ----------------------------------------------------------------------------------------------------
# Kriteria prefiltering
MIN_COUNT <- 10
MIN_SAMPLE <- 6

# Seleksi ASV
keep <- rowSums(cts >= MIN_COUNT) >= MIN_SAMPLE

# ASV Count Table hasil filtering
cts_f <- cts[keep,
  , drop = FALSE]

# Validasi hasil filtering
stopifnot(nrow(cts_f) > 0, all(is.finite(cts_f)), all(cts_f >= 0), all(cts_f == floor(cts_f)),
          all(colSums(cts_f) > 0))

# Menyeragamkan tipe data
storage.mode(cts_f) <- "integer"
ringkasan_filter <- data.frame(Tahap = c("Sebelum prefiltering", "Setelah prefiltering"),
  Jumlah_ASV = c(nrow(cts), nrow(cts_f)))
knitr::kable(ringkasan_filter, caption = "Ringkasan Prefiltering DESeq2")


## ----------------------------------------------------------------------------------------------------
# Mengambil metadata
coldata <- as(sample_data(ps_clean), "data.frame")

# Menyesuaikan urutan sampel
coldata <- coldata[colnames(cts_f),
  , drop = FALSE]

# Memastikan identitas sampel sesuai
stopifnot(identical(colnames(cts_f), rownames(coldata)))

# Matriks desain
X <- model.matrix(~ Depth + Fire, data = coldata)

# Memeriksa kelayakan model
stopifnot(qr(X)$rank == ncol(X))

# Membentuk objek DESeqDataSet
dds <- DESeqDataSetFromMatrix(countData = cts_f, colData = coldata, design = ~ Depth + Fire)
dds


## ----------------------------------------------------------------------------------------------------
# Pemodelan DESeq2
dds <- tryCatch(DESeq(dds, test = "Wald", sfType = "poscounts"), 
                error = function(e) {DESeq(dds, test = "Wald", sfType = "poscounts", 
                                           fitType = "local")})
# Nama koefisien model
resultsNames(dds)


## ----------------------------------------------------------------------------------------------------
# Faktor normalisasi
tabel_sf <- data.frame(Run = colnames(dds), Sample = coldata$Sample, Fire = coldata$Fire,
                       Depth = coldata$Depth, Size_Factor = sizeFactors(dds))
knitr::kable(tabel_sf, digits = 4, row.names = FALSE, caption = "Normalisasi Size Factor")

## ----------------------------------------------------------------------------------------------------
# Count sebelum normalisasi
knitr::kable(head(counts(dds, normalized = FALSE)[, 1:6]), caption = "Count Sebelum Normalisasi")

## ----------------------------------------------------------------------------------------------------
# Count setelah normalisasi
knitr::kable(head(counts(dds, normalized = TRUE)[, 1:6]), digits = 3, 
             caption = "Count Setelah Normalisasi")


## ----------------------------------------------------------------------------------------------------
# Visualisasi estimasi dispersi
plotDispEsts(dds)


## ----------------------------------------------------------------------------------------------------
# Ambang signifikansi
PADJ_CUTOFF <- 0.05

# Hasil Wald Test dan FDR
res <- results(dds, contrast = c("Fire", "Burned", "Control"), alpha = PADJ_CUTOFF, 
               pAdjustMethod = "BH")

# Mengubah hasil menjadi data frame
res_df <- as.data.frame(res)
res_df$ASV <- rownames(res_df)

# Contoh hasil pengujian
knitr::kable(head(res_df[order(res_df$padj),c("ASV", "baseMean", "log2FoldChange", "lfcSE",
                                              "stat", "pvalue", "padj")], 20), digits = 5,
             row.names = FALSE, caption = "Hasil Pengujian DESeq2")

## ----------------------------------------------------------------------------------------------------
# Ringkasan hasil DESeq2
summary(res)


## ----------------------------------------------------------------------------------------------------
res_df <- dplyr::left_join(res_df, tax_all[, c("ASV", "Label", "Nama", "Key", 
                                               "Rank", "RankNo", "Phylum", "Class", 
                                               "Order", "Family", "Genus")], by = "ASV")
# Menampilkan hasil penggabungan
knitr::kable(head(res_df[, c("ASV", "Phylum", "Class", "Family", "Genus", "baseMean",
                             "log2FoldChange", "padj")], 10), digits = 5, row.names = FALSE,
             caption = "Hasil DESeq2 dan Identifikasi Taksonomi")


## ----------------------------------------------------------------------------------------------------
# Klasifikasi hasil DESeq2
res_df$Status <- dplyr::case_when(is.na(res_df$padj) |
    !is.finite(res_df$log2FoldChange) ~
    "Tidak dievaluasi", res_df$padj < 0.05 &
    res_df$log2FoldChange >= 1 ~
    "Naik di Burned", res_df$padj < 0.05 &
    res_df$log2FoldChange <= -1 ~
    "Turun di Burned", TRUE ~ "NS")

# Ringkasan hasil
table(res_df$Status)

# Memilih ASV signifikan
hasil_ASV_signifikan <- res_df %>%
  dplyr::filter(Status %in% c("Naik di Burned", "Turun di Burned")) %>%
  dplyr::arrange(padj)

# Jumlah ASV signifikan
cat("Jumlah ASV signifikan:", nrow(hasil_ASV_signifikan))


## ----------------------------------------------------------------------------------------------------
top20_ASV <- hasil_ASV_signifikan %>%
  dplyr::select(ASV, Label, Phylum, baseMean, log2FoldChange, padj, Status) %>%
  head(20)
knitr::kable(top20_ASV, digits = 5, row.names = FALSE, caption = "20 ASV Signifikan Teratas")
write.csv(res_df, file.path(dir_out, "DESeq2_results_Burned_vs_Control.csv"), row.names = FALSE)


## ----------------------------------------------------------------------------------------------------
# Transformasi VST
vsd <- varianceStabilizingTransformation(dds, blind = TRUE)
# Matriks hasil transformasi
vst_mat <- assay(vsd)
# Pemeriksaan dimensi
dim(vst_mat)
saveRDS(vst_mat, file.path(dir_out, "vst_matrix.rds"))


## ----------------------------------------------------------------------------------------------------
# Ambang signifikansi
PADJ_CUTOFF <- 0.05
LFC_CUTOFF <- 1

STATUS_SIG <- c("Naik di Burned", "Turun di Burned")

# Menyiapkan data Volcano Plot
vol <- res_df %>%
  dplyr::filter(is.finite(padj), is.finite(log2FoldChange)) %>%
  dplyr::mutate(neg_log10_padj = -log10(pmax(padj, .Machine$double.xmin)))

# Memilih label taksa teratas
top_lab <- vol %>%
  dplyr::filter(Status %in% STATUS_SIG) %>%
  dplyr::arrange(padj) %>%
  head(12)

## ----------------------------------------------------------------------------------------------------
# Membuat Volcano Plot
p_vol <- ggplot(vol, aes(x = log2FoldChange, y = neg_log10_padj, color = Status)) +
  geom_point(alpha = 0.7, size = 2) + geom_hline(yintercept = -log10(PADJ_CUTOFF), 
                                                 linetype = "dashed") +
  geom_vline(xintercept = c(-LFC_CUTOFF, LFC_CUTOFF), linetype = "dashed") +
  scale_color_manual(values = c("Naik di Burned" = "#D7191C", "Turun di Burned" = "#2C7BB6",
                                "NS" = "grey70")) +
  labs(title = "Volcano Plot",
    x = "Log2 Fold Change", y = "-Log10 Adjusted P-Value", color = "Status") +
  theme_bw(base_size = 13)

# Menambahkan label taksa signifikan
if (nrow(top_lab) > 0) {p_vol <- p_vol + ggrepel::geom_text_repel(data = top_lab, 
                                                                  aes(label = Label),
                                                                  size = 3, max.overlaps = Inf,
                                                                  show.legend = FALSE)}
p_vol
ggsave(file.path(dir_fig, "Volcano_plot.png"), p_vol, width = 8, height = 6, dpi = 300)


## ----------------------------------------------------------------------------------------------------
# Memilih maksimal 30 ASV signifikan
top_ids <- res_df %>%
  dplyr::filter(
    !is.na(padj), padj < 0.05,
    abs(log2FoldChange) >= 1) %>%
  dplyr::arrange(padj) %>%
  head(30) %>%
  dplyr::pull(ASV)

# Jumlah ASV terpilih
length(top_ids)

## ----------------------------------------------------------------------------------------------------
# Memastikan data VST berbentuk matriks
vst_mat <- as.matrix(vst_mat)

# Memastikan ASV tersedia dalam matriks VST
stopifnot(all(top_ids %in% rownames(vst_mat)))

# Membentuk matriks heatmap
mat_heatmap <- vst_mat[top_ids,
  , drop = FALSE]

# Menghapus ASV tanpa variasi
if (nrow(mat_heatmap) > 0) {sd_asv <- apply(mat_heatmap, 1, sd)
  mat_heatmap <- mat_heatmap[is.finite(sd_asv) & sd_asv > 0,
    , drop = FALSE]}

# Memastikan identitas sampel sesuai
stopifnot(all(colnames(mat_heatmap) %in% rownames(coldata)))

# Membuat anotasi sampel
ann_col <- as.data.frame(coldata[colnames(mat_heatmap), c("Fire", "Depth"), drop = FALSE])
# Membuat Clustered Heatmap
if (nrow(mat_heatmap) > 0) {heatmap_plot <- pheatmap(mat_heatmap, scale = "row",
                                                     annotation_col = ann_col,
                                                     cluster_rows = nrow(mat_heatmap) >= 2,
                                                     cluster_cols = TRUE,
                                                     clustering_distance_rows = "euclidean",
                                                     clustering_distance_cols = "euclidean",
                                                     color = colorRampPalette(
                                                       c("navy", "white", "firebrick3"))(100),
                                                     fontsize_row = 8, fontsize_col = 8,
                                                     angle_col = 90, 
                                                  main = "Clustered Heatmap: Burned vs Control",
                                                  silent = TRUE)
  # Menampilkan grafik
  grid::grid.newpage()
  grid::grid.draw(heatmap_plot$gtable)

  # Menyimpan grafik
  ggsave(file.path(dir_fig, "Heatmap_signifikan.png"), plot = heatmap_plot$gtable, width = 12,
         height = 10, dpi = 300)} else {cat("Tidak terdapat ASV signifikan untuk ditampilkan.")}


## ----------------------------------------------------------------------------------------------------
# Varians setiap ASV
rv <- apply(vst_mat, 1, var)

# Seleksi maksimal 500 ASV
sel <- order(rv, decreasing = TRUE)[seq_len(min(500, length(rv)))]

# Analisis PCA
pca <- prcomp(t(vst_mat[sel, , drop = FALSE]), center = TRUE, scale. = FALSE)

# Persentase variansi
pct <- round(100 * pca$sdev^2 / sum(pca$sdev^2), 1)
pct[1:4]

# Menyusun data PCA
pca_df <- data.frame(pca$x[, seq_len(min(3, ncol(pca$x))), drop = FALSE],
  coldata[rownames(pca$x), c("Fire", "Depth", "Sample")])

## ----------------------------------------------------------------------------------------------------
# Visualisasi PCA
p_pca <- ggplot(pca_df, aes(PC1, PC2, color = Fire, shape = Depth)) + 
  geom_point(size = 4, alpha = 0.9) + scale_color_manual(
    values = c(Control = "#2C7BB6", Burned = "#D7191C")) + labs(
    title = "PCA Komunitas Mikroba Gambut (Data VST)", x = paste0("PC1 (", pct[1], "%)"),
    y = paste0("PC2 (", pct[2], "%)")) +
  theme_bw(base_size = 13)
p_pca
ggsave(file.path(dir_fig, "PCA_plot.png"), p_pca, width = 7, height = 5.5, dpi = 300)


## ----------------------------------------------------------------------------------------------------
# Informasi analisis
info_analisis <- list(bioproject = bioproject, err_scale = ERR_SCALE, trunc_f = TRUNC_F,
                      trunc_r = TRUNC_R, trim_left = TRIM_LEFT, min_count = MIN_COUNT, 
                      min_sample = MIN_SAMPLE, padj_cutoff = PADJ_CUTOFF, 
                      lfc_cutoff = LFC_CUTOFF, design = "~ Depth + Fire", 
                      contrast = "Burned vs Control", n_sample = ncol(cts_f),  
                      n_asv = nrow(cts_f))

# Menyimpan hasil analisis inti
saveRDS(list(res_df = res_df, vst_mat = vst_mat, coldata = coldata, pca_df = pca_df, pct = pct,
             tax_all = tax_all, cts_f = cts_f, info_analisis = info_analisis),
        file.path(dir_out, "hasil_inti.rds"), compress = "xz")
info_analisis


## ----------------------------------------------------------------------------------------------------
# Membaca hasil preprocessing
ps_clean <- readRDS(file.path(dir_out, "ps_clean.rds"))

# Membaca hasil analisis inti
hasil_inti <- readRDS(file.path(dir_out, "hasil_inti.rds"))

# Mengambil komponen hasil
res_df <- hasil_inti$res_df
vst_mat <- hasil_inti$vst_mat
coldata <- hasil_inti$coldata
pca_df <- hasil_inti$pca_df
pct <- hasil_inti$pct
tax_all <- hasil_inti$tax_all
cts_f <- hasil_inti$cts_f
info_analisis <- hasil_inti$info_analisis

STATUS_SIG <- c("Naik di Burned", "Turun di Burned")


## ----------------------------------------------------------------------------------------------------
# Mengambil seluruh ASV setelah cleaning
cts_all <- as(otu_table(ps_clean), "matrix")

# ASV sebagai baris
if (!taxa_are_rows(ps_clean)) {cts_all <- t(cts_all)}

# Pemeriksaan identitas
stopifnot(setequal(colnames(cts_all), rownames(coldata)), 
          setequal(rownames(cts_all), tax_all$ASV), all(colSums(cts_all) > 0))

# Menyesuaikan urutan sampel
cts_all <- cts_all[, rownames(coldata), drop = FALSE]

# Menghitung kelimpahan relatif(relative abundance)
rel <- sweep(cts_all, 2, colSums(cts_all), "/") * 100

# Validasi hasil
stopifnot(identical(colnames(rel), rownames(coldata)), 
          all(is.finite(rel)), all(rel >= 0), all(abs(colSums(rel) - 100) < 1e-6))

# Total kelimpahan relatif setiap sampel
round(colSums(rel), 2)


## ----------------------------------------------------------------------------------------------------
# Metadata untuk visualisasi
meta_kecil <- data.frame(
  Run = rownames(coldata),
  SampleLabel = coldata$Sample,
  Fire = coldata$Fire,
  Depth = coldata$Depth,
  stringsAsFactors = FALSE
)

# Urutan sampel
urut_sampel <- meta_kecil$SampleLabel[
  order(
    meta_kecil$Fire,
    meta_kecil$Depth,
    meta_kecil$SampleLabel
  )
]

# Fungsi pengelompokan taksonomi dominan
agg_top <- function(rel, group, n) {

  stopifnot(
    length(group) == nrow(rel),
    !anyNA(group)
  )

  # Agregasi kelimpahan
  g <- rowsum(
    rel,
    group
  )

  # Urutan berdasarkan kelimpahan rata-rata
  ord <- rownames(g)[
    order(
      rowMeans(g),
      decreasing = TRUE
    )
  ]

  # Kelompok dominan
  top <- head(ord, n)

  # Kelompok lainnya
  lain <- colSums(
    g[
      setdiff(
        rownames(g),
        top
      ),
      ,
      drop = FALSE
    ]
  )

  m <- rbind(
    g[top, , drop = FALSE],
    Lainnya = lain
  )

  # Memastikan total 100%
  stopifnot(
    all(
      abs(colSums(m) - 100) < 1e-6
    )
  )

  # Mengubah ke data frame
  df <- as.data.frame(
    as.table(m),
    stringsAsFactors = FALSE
  )

  names(df) <- c(
    "Taxon",
    "Run",
    "Abundance"
  )

  df$Taxon <- factor(
    df$Taxon,
    levels = c(
      top,
      "Lainnya"
    )
  )

  # Menggabungkan metadata
  df <- dplyr::left_join(
    df,
    meta_kecil,
    by = "Run"
  )

  df$SampleLabel <- factor(
    df$SampleLabel,
    levels = urut_sampel
  )

  df
}


## ----------------------------------------------------------------------------------------------------
# Mengambil informasi Phylum
fil <- tax_all$Phylum[match(rownames(rel), tax_all$ASV)]

# Mengisi taksonomi yang belum diketahui
fil[is.na(fil)] <- "Unclassified"

# Agregasi berdasarkan Phylum
rel_phylum <- rowsum(rel, group = fil)

# Mengurutkan berdasarkan rata-rata kelimpahan
rel_phylum <- rel_phylum[order(rowMeans(rel_phylum), 
                      decreasing = TRUE),
  , drop = FALSE]
head(rel_phylum[, 1:6])

## ----------------------------------------------------------------------------------------------------
# Memilih 10 Phylum dominan
top_phylum <- head(rownames(rel_phylum), 10)

# Menggabungkan Phylum lainnya
lain <- colSums(rel_phylum[!rownames(rel_phylum) %in% top_phylum,
    , drop = FALSE])
rel_phylum_top <- rbind(rel_phylum[top_phylum, , drop = FALSE], Lainnya = lain)

# Validasi
round(colSums(rel_phylum_top), 2)

## ----------------------------------------------------------------------------------------------------
# Mengubah matriks menjadi data frame
ph_long <- as.data.frame(as.table(rel_phylum_top), stringsAsFactors = FALSE)

# Menentukan nama kolom
names(ph_long) <- c("Taxon", "Run", "Abundance")

# Metadata sampel
meta_kecil <- data.frame(Run = rownames(coldata), SampleLabel = coldata$Sample,
                         Fire = coldata$Fire, Depth = coldata$Depth)

# Menggabungkan metadata
ph_long <- dplyr::left_join(ph_long, meta_kecil, by = "Run")

# Mengatur urutan taksonomi
ph_long$Taxon <- factor(ph_long$Taxon, levels = c(top_phylum, "Lainnya"))

# Menampilkan hasil
knitr::kable(head(ph_long), caption = "Kelimpahan Relatif Phylum")


## ----------------------------------------------------------------------------------------------------
# Identitas kelompok taksonomi
kunci <- tax_all[!duplicated(tax_all$Key), c("Key", "Nama")]

# Membuat nama kelompok unik
kunci$Label <- make.unique(kunci$Nama)

# Identitas taksonomi setiap ASV
grp_genus <- kunci$Label[match(tax_all$Key[match(rownames(rel), tax_all$ASV)], kunci$Key)]

# Agregasi berdasarkan taksonomi terdalam
rel_tax <- rowsum(rel, group = grp_genus)

# Mengurutkan berdasarkan rata-rata kelimpahan
rel_tax <- rel_tax[order(rowMeans(rel_tax), decreasing = TRUE),
  , drop = FALSE]

head(rel_tax[, 1:6])

## ----------------------------------------------------------------------------------------------------
# Memilih 15 kelompok taksonomi dominan
top_tax <- head(rownames(rel_tax), 15)

# Menggabungkan taksonomi lainnya
lain_tax <- colSums(
  rel_tax[!rownames(rel_tax) %in% top_tax,
          , drop = FALSE]
)

# Membentuk matriks kelimpahan relatif
rel_tax_top <- rbind(
  rel_tax[top_tax, , drop = FALSE],
  Lainnya = lain_tax
)

# Validasi total kelimpahan relatif
stopifnot(
  all(abs(colSums(rel_tax_top) - 100) < 1e-6)
)



## ----------------------------------------------------------------------------------------------------
# Menentukan warna setiap taksonomi
warna_taksa <- function(taksa) {kategori <- unique(as.character(taksa))
  cols <- grDevices::hcl.colors(length(kategori), palette = "Dark 3")
  names(cols) <- kategori
  if ("Lainnya" %in% names(cols)) {cols["Lainnya"] <- "grey70"}
  cols}
# Menghitung rata-rata kelimpahan relatif
rata_kel <- function(df) {df %>%
    dplyr::group_by(Fire, Depth, Taxon) %>%
    dplyr::summarise(Abundance = mean(Abundance),
      .groups = "drop")}

# Mengubah matriks menjadi data frame
ge_long <- as.data.frame(as.table(rel_tax_top), stringsAsFactors = FALSE)

# Menentukan nama kolom
names(ge_long) <- c("Taxon", "Run", "Abundance")

# Menggabungkan metadata
ge_long <- dplyr::left_join(ge_long, meta_kecil, by = "Run")

# Mengatur urutan taksonomi
ge_long$Taxon <- factor(ge_long$Taxon, levels = c(top_tax, "Lainnya"))


## ----------------------------------------------------------------------------------------------------
p_ph_grup <- ggplot(rata_kel(ph_long), aes(Fire, Abundance, fill = Taxon)) +
  geom_col(width = 0.8) + facet_wrap(~ Depth, nrow = 1) +
  scale_fill_manual(values = warna_taksa(ph_long$Taxon)) +
  labs(title = "Kelimpahan Relatif Phylum Berdasarkan Kondisi", x = "Kondisi Tanah", 
       y = "Kelimpahan Relatif (%)", fill = "Phylum") + theme_bw(base_size = 13)
p_ph_grup
ggsave(file.path(dir_fig, "Barplot_filum_kelompok.png"), p_ph_grup, width = 10, height = 5.5,
       dpi = 300)


## ----------------------------------------------------------------------------------------------------
p_ph_sampel <- ggplot(ph_long, aes(SampleLabel, Abundance, fill = Taxon)) + geom_col(
    width = 0.9) + facet_grid(. ~ Fire + Depth, scales = "free_x", space = "free_x") +
  scale_fill_manual(values = warna_taksa(ph_long$Taxon)) + 
  labs(title = "Kelimpahan Relatif Phylum Setiap Sampel", 
       x = "Sampel", y = "Kelimpahan Relatif (%)", fill = "Phylum") + theme_bw(
    base_size = 11) + theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1))
p_ph_sampel
ggsave(file.path(dir_fig, "Barplot_filum_sampel.png"), p_ph_sampel, width = 12, height = 5.5,
       dpi = 300)


## ----------------------------------------------------------------------------------------------------
p_ge_grup <- ggplot(rata_kel(ge_long), aes(Fire, Abundance, fill = Taxon)) + geom_col(
    width = 0.8) + facet_wrap(~ Depth, nrow = 1) +
  scale_fill_manual(values = warna_taksa(ge_long$Taxon)) +
  labs(title = "Kelimpahan Relatif 15 Kelompok Taksonomi Teratas", x = "Kondisi Tanah",
       y = "Kelimpahan Relatif (%)", fill = "Kelompok Taksonomi") + theme_bw(base_size = 12)
p_ge_grup
ggsave(file.path(dir_fig, "Barplot_genus_kelompok.png"), p_ge_grup, width = 11, height = 6,
       dpi = 200)


## ----------------------------------------------------------------------------------------------------
# Kandidat berdasarkan DESeq2
ind <- res_df %>%
  dplyr::filter(
    padj < 0.05,
    abs(log2FoldChange) >= 1
  ) %>%
  dplyr::arrange(padj)

# Jumlah kandidat
nrow(ind)

# Ringkasan kandidat
table(ind$Status)

## ----------------------------------------------------------------------------------------------------
# Menentukan kelompok sampel
is_ctrl <- coldata$Fire == "Control"
is_burn <- coldata$Fire == "Burned"

# Pemeriksaan sampel
stopifnot(!anyNA(coldata$Fire), all(is_ctrl | is_burn), any(is_ctrl), any(is_burn), identical(
    colnames(rel), rownames(coldata)))

# Jumlah sampel setiap kondisi
cat("Sampel Control:", sum(is_ctrl), "\n")
cat("Sampel Burned:", sum(is_burn), "\n")

# Mengambil ASV diferensial
ind <- res_df %>%
  dplyr::filter(Status %in% STATUS_SIG)

# Memeriksa identitas ASV
stopifnot(all(ind$ASV %in% rownames(rel)))
cat("Jumlah kandidat awal:", nrow(ind))


## ----------------------------------------------------------------------------------------------------
# Mengambil kelimpahan relatif ASV terpilih
r_asv <- rel[ind$ASV,
  , drop = FALSE]

# Rata-rata kelimpahan relatif
ind$rel_Control <- rowMeans(r_asv[, is_ctrl, drop = FALSE])
ind$rel_Burned <- rowMeans(r_asv[, is_burn, drop = FALSE])

# Prevalensi pada Control
ind$prev_Control <- 100 * rowMeans(r_asv[, is_ctrl, drop = FALSE] > 0)

# Prevalensi pada Burned
ind$prev_Burned <- 100 * rowMeans(r_asv[, is_burn, drop = FALSE] > 0)

# Arah perubahan kelimpahan
naik <- ind$Status == "Naik di Burned"

# Kelimpahan relatif pada kelompok yang diuntungkan
ind$rel_fav <- ifelse(naik, ind$rel_Burned, ind$rel_Control)

# Prevalensi pada kelompok yang diuntungkan
ind$prev_fav <- ifelse(naik, ind$prev_Burned, ind$prev_Control)

# Kategori kandidat
ind$Kategori <- ifelse(naik, "Kandidat indikator area terbakar", 
                       "Kandidat indikator area tidak terbakar")
table(ind$Kategori)


## ----------------------------------------------------------------------------------------------------
# Ambang kelimpahan relatif
MIN_RELABUND <- 0.1

# Ambang prevalensi
MIN_PREV_PCT <- 50

# Seleksi berdasarkan seluruh kriteria
ind$Memenuhi_kriteria <-
  ind$rel_fav >= MIN_RELABUND &
  ind$prev_fav >= MIN_PREV_PCT &
  ind$RankNo >= 3

# Ringkasan seleksi kandidat
ringkasan_bioindikator <- data.frame(Kriteria = c("Lolos DESeq2", "Kelimpahan relatif",
    "Prevalensi", "Resolusi taksonomi", "Lolos seluruh kriteria"),
  Jumlah_ASV = c(nrow(ind), sum(ind$rel_fav >= MIN_RELABUND), sum(ind$prev_fav >= MIN_PREV_PCT),
                 sum(ind$RankNo >= 3), sum(ind$Memenuhi_kriteria)))
knitr::kable(ringkasan_bioindikator, caption = "Ringkasan Seleksi Kandidat Bioindikator")


## ----------------------------------------------------------------------------------------------------
# Identifikasi taksonomi kandidat bioindikator
kandidat <- ind %>%
  dplyr::filter(Memenuhi_kriteria) %>%
  dplyr::group_by(Key, Nama, Rank, Phylum) %>%
  dplyr::summarise(Jumlah_ASV = n(), ASV = paste(ASV, collapse = ", "),
    .groups = "drop") %>%
  dplyr::arrange(desc(Jumlah_ASV))

# Menampilkan seluruh kelompok taksonomi kandidat
knitr::kable(kandidat[, c("Nama", "Rank", "Phylum", "Jumlah_ASV", "ASV")], row.names = FALSE,
             caption = "Kelompok Taksonomi Kandidat Bioindikator")

## ----------------------------------------------------------------------------------------------------
# Jumlah kelompok taksonomi unik
cat("Jumlah kandidat ASV:", sum(kandidat$Jumlah_ASV), "\n")

cat("Jumlah kelompok taksonomi unik:", nrow(kandidat))

## ----------------------------------------------------------------------------------------------------
# Lokasi berkas literatur
f_lit <- file.path("data", "literatur_bioindikator.csv")

# Informasi kajian literatur
kol_lit <- c("Fungsi_ekologis", "Hubungan_lingkungan", "Implikasi_restorasi", "Referensi")

# Kelompok taksonomi kandidat
kandidat <- ind %>%
  dplyr::filter(Memenuhi_kriteria) %>%
  dplyr::select(Key, Nama) %>%
  dplyr::distinct(Key, .keep_all = TRUE)

# Membaca literatur
if (file.exists(f_lit)) {lit <- read.csv(f_lit, stringsAsFactors = FALSE, 
                                         na.strings = c("", "NA"))
  stopifnot(all(c("Key", "Nama", kol_lit) %in% names(lit)))} else {

  # Membentuk tabel literatur kosong
  lit <- data.frame(Key = character(), Nama = character(), stringsAsFactors = FALSE)
  for (k in kol_lit) {lit[[k]] <- character()}}

# Memastikan identitas taksonomi unik
stopifnot(!anyNA(lit$Key), !anyDuplicated(lit$Key))

# Mengambil kandidat baru
baru <- kandidat[!kandidat$Key %in% lit$Key,
  , drop = FALSE]

# Menambahkan kandidat baru
if (nrow(baru) > 0) {for (k in kol_lit) {baru[[k]] <- NA_character_}
  lit <- rbind(lit[, names(baru), drop = FALSE], baru)}

# Menyimpan tabel literatur
if (!file.exists(f_lit) ||
  nrow(baru) > 0) {write.csv(lit, f_lit, row.names = FALSE, na = "")}

# Menampilkan tabel yang perlu dilengkapi
knitr::kable(
  lit,
  row.names = FALSE,
  caption = "Tabel Kajian Literatur Bioindikator"
)

## ----------------------------------------------------------------------------------------------------
# Membaca hasil kajian literatur
lit <- read.csv(
  f_lit,
  stringsAsFactors = FALSE,
  na.strings = c("", "NA")
)

# Memeriksa kelengkapan literatur
lit$Literatur_lengkap <- Reduce(
  `&`,
  lapply(
    lit[, kol_lit, drop = FALSE],
    function(x) {
      !is.na(x) & nzchar(trimws(as.character(x)))
    }
  )
)

# Menampilkan hasil kajian literatur
knitr::kable(
  lit[, c("Nama", kol_lit, "Literatur_lengkap")],
  row.names = FALSE,
  caption = "Hasil Kajian Literatur Kandidat Bioindikator"
)

## ----------------------------------------------------------------------------------------------------
# Ringkasan kelengkapan literatur
ringkasan_literatur <- data.frame(
  Keterangan = c(
    "Jumlah kelompok taksonomi",
    "Literatur lengkap",
    "Literatur belum lengkap"
  ),
  Jumlah = c(
    nrow(lit),
    sum(lit$Literatur_lengkap),
    sum(!lit$Literatur_lengkap)
  )
)

knitr::kable(
  ringkasan_literatur,
  caption = "Evaluasi Kelengkapan Kajian Literatur"
)


## ----------------------------------------------------------------------------------------------------
# Menggabungkan kandidat dengan literatur
ind_final <- ind %>%
  dplyr::select(ASV, Key, Label, Nama, Rank, Phylum, Family, Genus, baseMean, log2FoldChange,
    padj, rel_Control, rel_Burned, prev_Control, prev_Burned, Kategori, Memenuhi_kriteria) %>%
  dplyr::left_join(lit[, c("Key", kol_lit), drop = FALSE], by = "Key") %>%
  dplyr::arrange(dplyr::desc(Memenuhi_kriteria), padj)

# Pemeriksaan hasil penggabungan
stopifnot(nrow(ind_final) == nrow(ind), !anyDuplicated(ind_final$ASV))

# Pemeriksaan kelengkapan literatur
ind_final$Literatur_lengkap <- Reduce(`&`, lapply(ind_final[, kol_lit, drop = FALSE],
    function(x) {!is.na(x) &
        nzchar(trimws(as.character(x)))}))

# Menyimpan hasil
write.csv(ind_final, file.path(dir_out, "bioindikator_kandidat.csv"), row.names = FALSE)


## ----------------------------------------------------------------------------------------------------
# Memilih kandidat yang memenuhi seluruh kriteria
ind_plot <- ind_final %>%
  dplyr::filter(Memenuhi_kriteria)

# Visualisasi kandidat bioindikator
if (nrow(ind_plot) > 0) {p_ind <- ggplot(ind_plot, aes(x = log2FoldChange,
                                                       y = reorder(ASV, log2FoldChange), 
                                                       fill = Kategori)) + geom_col() +
  geom_vline(xintercept = 0, linetype = "dashed") + scale_fill_manual(values = c(
    "Kandidat indikator area terbakar" = "#D7191C", 
    "Kandidat indikator area tidak terbakar" = "#2C7BB6")) +
  labs(title = "Kandidat Bioindikator Ekologis", subtitle = "Burned vs Control", 
       x = "Log2 Fold Change", y = "ASV", fill = "Kategori") + theme_bw()
  print(p_ind)
  ggsave(file.path(dir_fig, "Bioindikator_kandidat.png"), p_ind, width = 9,
         height = 6, dpi = 300)} else {cat("Tidak terdapat kandidat yang memenuhi seluruh kriteria.")}


## ----------------------------------------------------------------------------------------------------
# Mengambil kandidat yang memenuhi seluruh kriteria
bio_final <- ind_final %>%
  dplyr::filter(Memenuhi_kriteria)

# Ringkasan kandidat berdasarkan kondisi
ringkasan_kandidat <- bio_final %>%
  dplyr::group_by(Kategori) %>%
  dplyr::summarise(
    Jumlah_ASV = n(),
    .groups = "drop")

knitr::kable(ringkasan_kandidat,
             caption = "Jumlah Kandidat
             Bioindikator Berdasarkan Kondisi")


## ----------------------------------------------------------------------------------------------------
# Ringkasan berdasarkan Phylum
ringkasan_filum <- bio_final %>%
  dplyr::group_by(Phylum, Kategori) %>%
  dplyr::summarise(Jumlah_ASV = n(),
    .groups = "drop") %>%
  dplyr::arrange(desc(Jumlah_ASV))

knitr::kable(
  ringkasan_filum,
  caption = "Distribusi Kandidat Bioindikator Berdasarkan Phylum"
)

## ----------------------------------------------------------------------------------------------------
tabel_bioindikator <- bio_final %>%
  dplyr::select(ASV, Nama, Rank, Phylum,
                log2FoldChange, padj,
                rel_Control, rel_Burned,
                prev_Control, prev_Burned,
                Kategori)
knitr::kable(tabel_bioindikator, 
             digits = 4, row.names = FALSE, caption = "Kandidat Bioindikator Ekologis Terpilih")

write.csv(tabel_bioindikator, file.path(dir_out, "Bioindikator_terpilih.csv"), row.names = FALSE)


## ----------------------------------------------------------------------------------------------------
# Menyiapkan data aplikasi
app_data <- list(
  info = info_analisis,
  metadata = coldata,
  results = res_df,
  vst = vst_mat,
  pca = pca_df,
  pca_variance = pct,
  phylum = ph_long,
  taxonomy = ge_long,
  bioindicator = ind_final,
  n_asv_clean = ntaxa(ps_clean),
  total_reads = sum(sample_sums(ps_clean))
)

# Menyimpan data aplikasi
saveRDS(
  app_data,
  "C:/perkuliahan/Sem 7/Tests/app/data/app_data.rds",
  compress = "xz"
)


## ----------------------------------------------------------------------------------------------------
# Membaca hasil penyimpanan
app_check <- readRDS("app/data/app_data.rds")

# Nama komponen
names(app_check)

# Dimensi hasil DESeq2
dim(app_check$results)

# Dimensi matriks VST
dim(app_check$vst)

# Jumlah sampel
nrow(app_check$metadata)

# Jumlah ASV signifikan
sum(app_check$results$Status %in% STATUS_SIG)

# Jumlah kandidat bioindikator
sum(app_check$bioindicator$Memenuhi_kriteria)

