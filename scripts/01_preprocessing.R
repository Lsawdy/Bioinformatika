#2.Persiapan
##2.1 Installasi dan pemanggilan package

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

## 2.2 Membuat Folder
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

#3. Pengumpulan Data
##3.1 Menentukan Sumber Dataset
Dataset yang digunakan dalam proyek ini merupakan data mikrobioma tanah gambut tropis yang berasal dari NCBI BioProject PRJNA772087. Dataset tersebut mencakup sampel tanah gambut tidak terbakar (Intact) dan tanah gambut terdampak kebakaran (Fire-affected) pada tiga variasi kedalaman.
```{r}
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

## 3.2 Pengambilan Metadata
```{r}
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
#4. Exploratory Data Analysis (EDA)
##4.1 Pemeriksaan Dimensi dan Struktur Data

# Dimensi dataset
dim(metadata)
# Nama Variabel
colnames(metadata)

# Menampilkan informasi penting metadata
metadata_ringkas <- metadata %>%
  dplyr::select(any_of(c("Run", "Experiment", "BioSample", "Sample Name", "LibraryStrategy",
                         "Assay Type", "LibraryLayout", "Model", "spots")))
knitr::kable(head(metadata_ringkas), caption = "Contoh Metadata Penelitian")

##4.2 Pemeriksaan Karakteristik Sekuensing
# Jenis sequencing
if ("LibraryStrategy" %in% names(metadata)) {table(metadata$LibraryStrategy)
} else { table(metadata$`Assay Type`)}

# Platform sequencing
if ("Platform" %in% names(metadata)) {print(table(metadata$Platform))}

# Instrumen sequencing
if ("Model" %in% names(metadata)) {print(table(metadata$Model))}

# Jenis organisme
if ("ScientificName" %in% names(metadata)) {print(table(metadata$ScientificName))}
```
##4.3 Pemeriksaan Jumlah Eksperimen dan Sampel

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

## 4.4 Seleksi Dataset Amplicon
Dataset memiliki dua jenis sekuensing, yaitu Whole Genome Sequencing (WGS) dan amplicon sequencing. Penelitian ini menggunakan amplicon sequencing karena berfokus pada analisis kelimpahan komunitas mikroorganisme berdasarkan ASV gen 16S rRNA dengan primer 515F dan 926R.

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
##4.5 Informasi Dataset Terpilih
informasi_dataset <- metadata_terpilih %>%
  dplyr::select(any_of(c("Run", "Experiment",  "BioSample", "SampleName", "LibraryStrategy",
                         "Assay Type", "LibraryLayout", "Model", "spots", "bases", "size_MB")))
knitr::kable(informasi_dataset, caption = "Informasi Dataset Terpilih")

#4.6 Pengelompokan Kondisi dan Kedalaman Sampel
Pengelompokan dilakukan berdasarkan identitas sampel. Sampel dengan huruf awal B menunjukkan tanah terbakar, sedangkan sampel dengan huruf awal C menunjukkan tanah tidak terbakar.
Kode	Keterangan
B pada posisi pertama	Burned
C pada posisi pertama	Control
A	Kedalaman 0–5 cm
P	Kedalaman 35–40 cm
B pada posisi kedua	Kedalaman 95–100 cm
1–4	Nomor sampel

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
                         `Sample Name` = sample_id, fire = kondisi, Depth = kedalaman, check.names = FALSE)} else {meta_amp <- metadata_terpilih}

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

##4.7 Pemeriksaan Distribusi Sampel

# Distribusi kondisi dan kedalaman
tab_desain <- table(meta$Fire, meta$Depth)
knitr::kable(addmargins(tab_desain), caption = "Distribusi Sampel Penelitian")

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
```
4.8 Validasi dan Penyimpanan Metadata

# Pemeriksaan kelengkapan metadata
stopifnot(nrow(meta) == 24, !anyNA(meta$Run), !anyDuplicated(meta$Run)
          , !anyDuplicated(meta$Sample), !anyNA(meta$Fire), !anyNA(meta$Depth), 
          all(tab_desain == 4))

# Menyimpan metadata final
write.csv(meta, file.path("data", "metadata_analisis.csv"), row.names = FALSE)

# Menyimpan nomor SRR
writeLines(meta$Run, "data/SRR_Acc_List.txt")

Interpretasi:
  Data terdiri atas 24 sampel dengan dua kondisi tanah dan tiga kedalaman. Setiap kombinasi kondisi dan kedalaman memiliki empat sampel sehingga jumlah sampel pada setiap kelompok seimbang.
#5. Preprocessing Data Mikrobioma
Preprocessing dilakukan untuk mengubah data FASTQ menjadi tabel cacah ASV dan tabel taksonomi yang dapat digunakan dalam analisis DESeq2 dan analisis komposisi mikrobioma.
## 5.1 Pengambilan Alamat FASTQ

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

##5.2 Pengunduhan Data FASTQ
Pengunduhan dilakukan menggunakan alamat FASTQ dari ENA. Pemeriksaan checksum MD5 digunakan untuk memastikan bahwa file yang diperoleh sesuai dengan file sumber.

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

##5.3 Pemeriksaan Kelengkapan FASTQ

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
##5.4 Pemeriksaan Phred Quality Score
Pemeriksaan kualitas dilakukan untuk mengetahui karakteristik Q-score pada data FASTQ. Informasi tersebut digunakan untuk mengevaluasi kualitas pembacaan sekuens dan menentukan pendekatan estimasi kesalahan.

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

##5.5 Pemeriksaan Panjang Reads dan Primer
Penelitian menggunakan primer 515F dan 926R untuk wilayah V4–V5 gen 16S rRNA. Pemeriksaan dilakukan untuk memastikan bahwa primer masih terdapat pada awal reads sebelum dilakukan trimming.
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

knitr::kable(panjang_reads, row.names = FALSE, caption = "Panjang Reads Sebelum Trimming")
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

summary(tab_primer[, -1])

# Memastikan primer ditemukan pada sebagian besar reads
stopifnot(!anyNA(tab_primer$R1_berprimer_pct), !anyNA(tab_primer$R2_berprimer_pct),
          all(tab_primer$R1_berprimer_pct >= 80, tab_primer$R2_berprimer_pct >= 80))
write.csv(tab_primer, file.path(dir_out, "primer_check.csv"), row.names = FALSE)

##5.7 Filtering dan Trimming
Filtering digunakan untuk membuang reads yang tidak memenuhi kriteria kualitas. Trimming digunakan untuk menghapus primer dan memotong bagian sekuens sesuai panjang yang ditentukan.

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

# Jumlah reads awal
sum(out[, "reads.in"])

# Jumlah reads setelah filtering
sum(out[, "reads.out"])

# Persentase reads yang dipertahankan
round(100 * sum(out[, "reads.out"]) /sum(out[, "reads.in"]), 2)

# Ringkasan retensi setiap sampel
summary(out[, "reads.out"] /out[, "reads.in"])

##5.8 Quality Control Setelah Filtering

qc_filtered <- do.call(rbind, lapply(c(filtFs, filtRs), cek_kualitas))

# Identitas arah reads
qc_filtered$arah <- c(rep("R1", length(filtFs)), rep("R2", length(filtRs)))
rownames(qc_filtered) <- NULL

# Ringkasan kualitas
knitr::kable(qc_filtered, caption = "Kualitas Reads Setelah Filtering")
write.csv(qc_filtered, file.path(dir_out, "quality_check_filtered.csv"), row.names = FALSE)

##5.9 Estimasi Kesalahan Sekuensing
```{r}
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
##5.10 Pembentukan Model Kesalahan Sekuensing
Model kesalahan dibentuk berdasarkan hubungan antara Phred quality score dan probabilitas kesalahan pembacaan basa.
$$P(error)=10^{-Q/10}$$
  Model tersebut menggunakan asumsi bahwa probabilitas kesalahan substitusi dibagi secara merata terhadap tiga kemungkinan basa lainnya.
```{r}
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

# Validasi model galat
stopifnot(all(dim(err_fixed) == c(16, 42)), all(is.finite(err_fixed)), 
          all(err_fixed > 0 & err_fixed < 1))

# Memastikan probabilitas berjumlah satu
for (basa in c("A", "C", "G", "T")) {idx <- substr(rownames(err_fixed), 1, 1) == basa
stopifnot(all(abs(colSums(err_fixed[idx, , drop = FALSE]) - 1) < 1e-10))}

# Contoh probabilitas pada Q3 dan Q30
round(err_fixed[c("A2A", "A2C"), c("3", "30")], 5)

Penyimpanan Hasil Komputasi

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

##5.11 Denoising dan Penggabungan Paired-end Reads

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
##5.12 Pembentukan ASV Count Table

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

##5.13 Filtering Panjang Sekuens
Filtering panjang sekuens dilakukan berdasarkan panjang sekuens yang paling sering ditemukan dengan toleransi 15 basa.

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

##5.14 Penghapusan Chimera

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
```
##5.15 Evaluasi Preprocessing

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

# Ringkasan tingkat penggabungan
cat("Median tingkat penggabungan:", median(track$merge_rate, na.rm = TRUE), "%\n")
```
##5.16 Identifikasi Taksonomi Mikroorganisme
Identifikasi taksonomi dilakukan menggunakan database SILVA versi 138.1.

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

# Dimensi tabel taksonomi
dim(taxa)

##5.17 Konstruksi Objek Phyloseq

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

##5.18 Filtering Taksonomi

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

# Ringkasan sequencing depth
summary(sample_sums(ps_clean))

##5.19 Penyusunan Identitas Taksonomi ASV
Bagian ini digunakan untuk mendapatkan nama taksonomi terdalam yang berhasil diidentifikasi pada setiap ASV. Apabila genus tidak diketahui, digunakan tingkatan taksonomi yang tersedia.
```{r}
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

# Ringkasan tingkatan taksonomi
table(tax_all$Rank)
##5.20 Penyimpanan Hasil Preprocessing
saveRDS(ps_clean, file.path(dir_out, "ps_clean.rds"))
write.csv(tax_all, file.path(dir_out, "taxonomy_ASV.csv"), row.names = FALSE)
# Ringkasan data akhir
ringkasan_phyloseq <- data.frame(Keterangan = c("Jumlah Sampel", "Jumlah ASV", "Total Reads"),
                                 Jumlah = c(nsamples(ps_clean), ntaxa(ps_clean), sum(sample_sums(ps_clean))))
knitr::kable(ringkasan_phyloseq, caption = "Ringkasan Data Mikrobioma")