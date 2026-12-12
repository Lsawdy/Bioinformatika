#A. Pemanggilan Package dan Data

library(shiny)
library(ggplot2)
library(dplyr)
library(pheatmap)
library(DT)

# Membaca hasil analisis
d <- readRDS("data/app_data.rds")

# Warna kondisi tanah
warna_kondisi <- c(
  Control = "#2C7BB6",
  Burned = "#D7191C"
)

# Warna status DESeq2
warna_status <- c(
  "Naik di Burned" = "#D7191C",
  "Turun di Burned" = "#2C7BB6",
  "NS" = "grey70",
  "Tidak dievaluasi" = "grey90"
)

# Warna kedalaman
warna_depth <- c(
  "0_5" = "#FEE08B",
  "D35_40" = "#66C2A5",
  "D95_100" = "#5E4FA2"
)

# Status signifikan
STATUS_SIG <- c(
  "Naik di Burned",
  "Turun di Burned"
)

# Warna taksonomi
warna_taksa <- function(taksa) {
  
  kategori <- unique(as.character(taksa))
  
  cols <- hcl.colors(
    length(kategori),
    palette = "Dark 3"
  )
  
  names(cols) <- kategori
  
  if ("Lainnya" %in% names(cols)) {
    cols["Lainnya"] <- "grey70"
  }
  
  cols
}

#B. User Interface (UI)

ui <- fluidPage(
  
  titlePanel(
    "PeatBio: Tropical Peatland Microbiome Explorer"
  ),
  
  sidebarLayout(
    
    sidebarPanel(
      
      h4("Pengaturan Analisis"),
      
      sliderInput(
        "padj",
        "Adjusted p-value:",
        min = 0.001,
        max = 0.10,
        value = 0.05,
        step = 0.001
      ),
      
      sliderInput(
        "lfc",
        "Minimum Absolut Log2 Fold Change:",
        min = 0,
        max = 5,
        value = 1,
        step = 0.1
      ),
      
      sliderInput(
        "nheat",
        "Jumlah Maksimum ASV Heatmap:",
        min = 5,
        max = 50,
        value = 30,
        step = 5
      ),
      
      hr(),
      
      h4("Ringkasan Analisis"),
      
      verbatimTextOutput("ringkasan"),
      
      width = 3
    ),
    
    mainPanel(
      
      tabsetPanel(
        
        tabPanel(
          
          "Beranda",
          
          h2("PeatBio"),
          
          h4("Kelompok 7 - Bioinformatika"),
          
          p(
            "Aplikasi eksplorasi perubahan komunitas
            mikrobioma tanah gambut tropis berdasarkan
            kondisi kebakaran."
          ),
          
          h3("Informasi Dataset"),
          
          tableOutput("informasi_dataset"),
          
          h3("Sumber Data"),
          
          tags$a(
            "NCBI BioProject PRJNA772087",
            href = paste0(
              "https://www.ncbi.nlm.nih.gov/",
              "bioproject/PRJNA772087"
            ),
            target = "_blank"
          ),
          
          h3("Publikasi Asli"),
          
          p(
            "Bandla et al. (2024).
            Elevated methane flux in a tropical
            peatland post-fire is linked to
            depth-dependent changes in peat
            microbiome assembly."
          ),
          
          tags$a(
            "Artikel Penelitian",
            href = paste0(
              "https://doi.org/",
              "10.1038/s41522-024-00478-9"
            ),
            target = "_blank"
          ),
          
          h3("Akses dan Lisensi Data"),
          
          p(
            "Dataset tersedia melalui NCBI SRA.
            Penggunaan mengikuti kebijakan NCBI
            dan ketentuan pemilik data.
            Lisensi khusus dataset belum terverifikasi."
          ),
          
          tags$a(
            "NCBI Data Usage Policies",
            href = paste0(
              "https://www.ncbi.nlm.nih.gov/",
              "home/about/policies/"
            ),
            target = "_blank"
          ),
          
          h3("Tujuan Pembangunan Berkelanjutan"),
          
          p("SDG 13: Climate Action"),
          
          p("SDG 15: Life on Land")
          
        ),
        
        tabPanel(
          
          "PCA",
          
          h3("Principal Component Analysis"),
          
          plotOutput(
            "pca_plot",
            height = "550px"
          ),
          
          p(
            "PCA menunjukkan pola variasi komunitas
            mikroba berdasarkan matriks VST."
          )
          
        ),
        
        tabPanel(
          
          "Volcano Plot",
          
          h3("Differential Abundance Analysis"),
          
          plotOutput(
            "volcano_plot",
            height = "550px"
          ),
          
          p(
            "Warna merah menunjukkan peningkatan
            kelimpahan ASV pada Burned, sedangkan
            warna biru menunjukkan penurunan."
          )
          
        ),
        
        tabPanel(
          
          "Clustered Heatmap",
          
          h3("Clustered Heatmap (Row Z-Score)"),
          
          plotOutput(
            "heatmap_plot",
            height = "800px"
          )
          
        ),
        
        tabPanel(
          
          "Tabel Taksonomi",
          
          h3("Hasil Analisis DESeq2"),
          
          checkboxInput(
            "signifikan",
            "Tampilkan hanya ASV signifikan",
            value = TRUE
          ),
          
          downloadButton(
            "download_data",
            "Unduh Hasil Analisis"
          ),
          
          DTOutput("tabel_taksa")
          
        ),
        
        tabPanel(
          
          "Relative Abundance",
          
          h3("Kelimpahan Relatif Mikrobioma"),
          
          radioButtons(
            "tingkatan",
            "Tingkatan Taksonomi:",
            choices = c(
              "Phylum" = "phylum",
              "Taksonomi Terdalam" = "taxonomy"
            )
          ),
          
          radioButtons(
            "jenis_barplot",
            "Jenis Visualisasi:",
            choices = c(
              "Rata-rata Kelompok" = "kelompok",
              "Setiap Sampel" = "sampel"
            )
          ),
          
          plotOutput(
            "relative_plot",
            height = "650px"
          )
          
        ),
        
        tabPanel(
          
          "Bioindikator",
          
          h3("Kandidat Bioindikator Ekologis"),
          
          p(
            "Kandidat bioindikator menggunakan
            kriteria awal penelitian:
            padj < 0.05, |Log2FC| >= 1,
            kelimpahan relatif >= 0.1%,
            prevalensi >= 50%, dan resolusi
            taksonomi minimal Class."
          ),
          
          p(
            "Kriteria kandidat bersifat tetap
            dan tidak mengikuti slider eksplorasi."
          ),
          
          plotOutput(
            "bioindikator_plot",
            height = "650px"
          ),
          
          DTOutput("tabel_bioindikator")
          
        ),
        
        tabPanel(
          
          "Edukasi",
          
          h3("Cara Membaca Hasil Analisis"),
          
          h4("Log2 Fold Change"),
          
          p(
            "Nilai positif menunjukkan estimasi
            kelimpahan lebih tinggi pada Burned.
            Nilai negatif menunjukkan estimasi
            kelimpahan lebih rendah pada Burned."
          ),
          
          h4("Adjusted p-value"),
          
          p(
            "Adjusted p-value merupakan p-value
            yang dikoreksi terhadap pengujian
            berganda menggunakan metode FDR."
          ),
          
          h4("PCA"),
          
          p(
            "PCA mereduksi dimensi data menjadi
            komponen utama yang menjelaskan
            variasi komunitas mikroba."
          ),
          
          h4("Clustered Heatmap"),
          
          p(
            "Warna menunjukkan kelimpahan VST
            yang telah distandarisasi pada
            masing-masing ASV."
          ),
          
          h4("Keterbatasan"),
          
          p(
            "Analisis menggunakan data observasional
            dan model kesalahan sekuensing nominal.
            Fungsi ekologis belum diukur secara
            langsung melalui data 16S rRNA."))), width = 9)))

#C. Server

server <- function(input, output, session) {
  
  # ======================================
  # 1. INFORMASI DATASET
  # ======================================
  
  output$informasi_dataset <- renderTable({
    
    data.frame(
      
      Keterangan = c(
        "BioProject",
        "Jumlah Sampel",
        "Jumlah ASV Bersih",
        "ASV Dianalisis DESeq2",
        "Total Reads",
        "Desain Model",
        "Perbandingan"
      ),
      
      Informasi = c(
        d$info$bioproject,
        nrow(d$metadata),
        d$n_asv_clean,
        nrow(d$results),
        d$total_reads,
        d$info$design,
        d$info$contrast
      )
      
    )
    
  })
  
  
  # ======================================
  # 2. FILTER INTERAKTIF DESEQ2
  # ======================================
  
  hasil_reaktif <- reactive({
    
    d$results %>%
      
      mutate(
        
        Status = case_when(
          
          is.na(padj) |
            !is.finite(log2FoldChange) ~
            "Tidak dievaluasi",
          
          padj < input$padj &
            log2FoldChange > 0 &
            log2FoldChange >= input$lfc ~
            "Naik di Burned",
          
          padj < input$padj &
            log2FoldChange < 0 &
            log2FoldChange <= -input$lfc ~
            "Turun di Burned",
          
          TRUE ~ "NS"
          
        )
        
      )
    
  })
  
  
  # ======================================
  # 3. RINGKASAN HASIL
  # ======================================
  
  output$ringkasan <- renderPrint({
    
    hasil <- hasil_reaktif()
    
    cat(
      "Total ASV:", nrow(hasil), "\n"
    )
    
    cat(
      "Naik di Burned:",
      sum(hasil$Status == "Naik di Burned"),
      "\n"
    )
    
    cat(
      "Turun di Burned:",
      sum(hasil$Status == "Turun di Burned"),
      "\n"
    )
    
    cat(
      "Tidak Signifikan:",
      sum(hasil$Status == "NS"),
      "\n"
    )
    
    cat(
      "Tidak Dievaluasi:",
      sum(hasil$Status == "Tidak dievaluasi"),
      "\n"
    )
    
    cat(
      "Total Signifikan:",
      sum(hasil$Status %in% STATUS_SIG),
      "\n"
    )
    
  })
  
  
  # ======================================
  # 4. PCA
  # ======================================
  
  output$pca_plot <- renderPlot({
    
    ggplot(
      
      d$pca,
      
      aes(
        PC1,
        PC2,
        color = Fire,
        shape = Depth
      )
      
    ) +
      
      geom_point(size = 4, alpha = 0.9) +
      
      scale_color_manual(
        values = warna_kondisi
      ) +
      
      labs(
        title = "PCA Komunitas Mikroba Gambut",
        x = paste0(
          "PC1 (", d$pca_variance[1], "%)"
        ),
        y = paste0(
          "PC2 (", d$pca_variance[2], "%)"
        )
      ) +
      
      theme_bw(base_size = 13)
    
  }, res = 100)
  
  
  # ======================================
  # 5. VOLCANO PLOT
  # ======================================
  
  output$volcano_plot <- renderPlot({
    
    vol <- hasil_reaktif() %>%
      
      filter(
        is.finite(padj),
        is.finite(log2FoldChange)
      ) %>%
      
      mutate(
        neg_log10_padj = -log10(
          pmax(padj, .Machine$double.xmin)
        )
      )
    
    validate(
      need(
        nrow(vol) > 0,
        "Tidak terdapat ASV yang dapat ditampilkan."
      )
    )
    
    ggplot(
      
      vol,
      
      aes(
        x = log2FoldChange,
        y = neg_log10_padj,
        color = Status
      )
      
    ) +
      
      geom_point(
        alpha = 0.8,
        size = 2.5
      ) +
      
      geom_hline(
        yintercept = -log10(input$padj),
        linetype = "dashed"
      ) +
      
      geom_vline(
        xintercept = c(
          -input$lfc,
          input$lfc
        ),
        linetype = "dashed"
      ) +
      
      scale_color_manual(
        values = warna_status
      ) +
      
      labs(
        title = "Volcano Plot: Burned vs Control",
        x = "Log2 Fold Change",
        y = "-Log10 Adjusted P-Value"
      ) +
      
      theme_bw(base_size = 13)
    
  }, res = 100)
  
  
  # ======================================
  # 6. CLUSTERED HEATMAP
  # ======================================
  
  output$heatmap_plot <- renderPlot({
    
    top_ids <- hasil_reaktif() %>%
      
      filter(Status %in% STATUS_SIG) %>%
      
      arrange(padj) %>%
      
      head(input$nheat) %>%
      
      pull(ASV)
    
    validate(
      need(
        length(top_ids) > 0,
        "Tidak ada ASV signifikan pada ambang ini."
      )
    )
    
    # Matriks VST
    mat <- d$vst[
      top_ids,
      ,
      drop = FALSE
    ]
    
    # Menghapus baris tanpa variasi
    sd_asv <- apply(mat, 1, sd)
    
    mat <- mat[
      is.finite(sd_asv) & sd_asv > 0,
      ,
      drop = FALSE
    ]
    
    validate(
      need(
        nrow(mat) > 0,
        "Tidak terdapat ASV dengan variasi yang cukup."
      )
    )
    
    # Anotasi sampel
    ann_col <- as.data.frame(
      
      d$metadata[
        colnames(mat),
        c("Fire", "Depth"),
        drop = FALSE
      ]
      
    )
    
    # Warna anotasi
    ann_colors <- list(
      Fire = warna_kondisi,
      Depth = warna_depth
    )
    
    # Heatmap sesuai konsep materi dosen
    pheatmap(
      
      mat,
      
      scale = "row",
      
      annotation_col = ann_col,
      
      annotation_colors = ann_colors,
      
      cluster_rows = nrow(mat) >= 2,
      
      cluster_cols = TRUE,
      
      clustering_distance_rows = "euclidean",
      
      clustering_distance_cols = "euclidean",
      
      color = colorRampPalette(
        c("navy", "white", "firebrick3")
      )(100),
      
      fontsize_row = 8,
      
      fontsize_col = 8,
      
      angle_col = 90,
      
      main = paste0(
        "Clustered Heatmap (n = ",
        nrow(mat),
        " ASV)"
      )
      
    )
    
  }, res = 100)
  
  
  # ======================================
  # 7. TABEL TAKSONOMI
  # ======================================
  
  data_tabel <- reactive({
    
    hasil <- hasil_reaktif()
    
    if (input$signifikan) {
      
      hasil <- hasil %>%
        filter(Status %in% STATUS_SIG)
      
    }
    
    hasil %>%
      
      select(
        ASV,
        Nama,
        Rank,
        Phylum,
        Family,
        Genus,
        baseMean,
        log2FoldChange,
        padj,
        Status
      ) %>%
      
      arrange(padj)
    
  })
  
  
  output$tabel_taksa <- renderDT({
    
    datatable(
      
      data_tabel(),
      
      rownames = FALSE,
      
      filter = "top",
      
      options = list(
        pageLength = 10,
        scrollX = TRUE
      )
      
    ) %>%
      
      formatRound(
        c("baseMean", "log2FoldChange"),
        digits = 4
      ) %>%
      
      formatSignif(
        "padj",
        digits = 4
      )
    
  })
  
  
  output$download_data <- downloadHandler(
    
    filename = function() {
      
      paste0(
        "DESeq2_results_",
        Sys.Date(),
        ".csv"
      )
      
    },
    
    content = function(file) {
      
      write.csv(
        data_tabel(),
        file,
        row.names = FALSE
      )
      
    }
    
  )
  
  
  # ======================================
  # 8. RELATIVE ABUNDANCE
  # ======================================
  
  output$relative_plot <- renderPlot({
    
    if (input$tingkatan == "phylum") {
      
      df <- d$phylum
      
    } else {
      
      df <- d$taxonomy
      
    }
    
    warna <- warna_taksa(df$Taxon)
    
    if (input$jenis_barplot == "kelompok") {
      
      df <- df %>%
        
        group_by(Fire, Depth, Taxon) %>%
        
        summarise(
          Abundance = mean(Abundance),
          .groups = "drop"
        )
      
      ggplot(
        df,
        aes(Fire, Abundance, fill = Taxon)
      ) +
        
        geom_col(width = 0.8) +
        
        facet_wrap(
          ~ Depth,
          nrow = 1
        ) +
        
        scale_fill_manual(values = warna) +
        
        labs(
          title = "Kelimpahan Relatif Kelompok",
          x = "Kondisi Tanah",
          y = "Kelimpahan Relatif (%)",
          fill = "Taksonomi"
        ) +
        
        theme_bw(base_size = 12)
      
    } else {
      
      ggplot(
        
        df,
        
        aes(
          SampleLabel,
          Abundance,
          fill = Taxon
        )
        
      ) +
        
        geom_col(width = 0.9) +
        
        facet_grid(
          . ~ Fire + Depth,
          scales = "free_x",
          space = "free_x"
        ) +
        
        scale_fill_manual(values = warna) +
        
        labs(
          title = "Kelimpahan Relatif Setiap Sampel",
          x = "Sampel",
          y = "Kelimpahan Relatif (%)",
          fill = "Taksonomi"
        ) +
        
        theme_bw(base_size = 11) +
        
        theme(
          axis.text.x = element_text(
            angle = 90,
            vjust = 0.5,
            hjust = 1
          )
        )
      
    }
    
  }, res = 100)
  
  
  # ======================================
  # 9. BIOINDIKATOR EKOLOGIS
  # ======================================
  
  bio_final <- reactive({
    
    d$bioindicator %>%
      
      filter(Memenuhi_kriteria)
    
  })
  
  
  output$bioindikator_plot <- renderPlot({
    
    df <- bio_final()
    
    validate(
      need(
        nrow(df) > 0,
        "Tidak terdapat kandidat bioindikator."
      )
    )
    
    ggplot(
      
      df,
      
      aes(
        x = log2FoldChange,
        y = reorder(ASV, log2FoldChange),
        fill = Kategori
      )
      
    ) +
      
      geom_col() +
      
      geom_vline(
        xintercept = 0,
        linetype = "dashed"
      ) +
      
      scale_fill_manual(
        
        values = c(
          "Kandidat indikator area terbakar" =
            "#D7191C",
          
          "Kandidat indikator area tidak terbakar" =
            "#2C7BB6"
        )
        
      ) +
      
      labs(
        title = "Kandidat Bioindikator Ekologis",
        x = "Log2 Fold Change",
        y = "ASV",
        fill = "Kategori"
      ) +
      
      theme_bw()
    
  }, res = 100)
  
  
  output$tabel_bioindikator <- renderDT({
    
    tabel <- bio_final() %>%
      
      select(
        ASV,
        Nama,
        log2FoldChange,
        padj,
        rel_Control,
        rel_Burned,
        prev_Control,
        prev_Burned,
        Kategori,
        Fungsi_ekologis,
        Hubungan_lingkungan,
        Implikasi_restorasi,
        Referensi,
        Literatur_lengkap
      )
    
    datatable(
      
      tabel,
      
      rownames = FALSE,
      
      filter = "top",
      
      options = list(
        pageLength = 10,
        scrollX = TRUE
      )
      
    ) %>%
      
      formatRound(
        c(
          "log2FoldChange",
          "rel_Control",
          "rel_Burned",
          "prev_Control",
          "prev_Burned"
        ),
        digits = 3
      ) %>%
      
      formatSignif(
        "padj",
        digits = 4
      )
    
  })
  
}
# Menjalankan aplikasi
shinyApp(
  ui = ui,
  server = server
)

rsconnect::deployApp(
  appDir = "app",
  appName = "peatbio-kelompok7",
  account = "louisawdy"
)