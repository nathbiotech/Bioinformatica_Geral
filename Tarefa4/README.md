# Docking Molecular

Estrutura no PDB (Protein Data Bank): [1PN4](https://www.10xgenomics.com/datasets/40k-mixture-of-cells-dissociated-from-4-fixed-mouse-tissues-using-manual-dissociation-multiplexed-samples-4-probe-barcodes-1-standard](https://www.rcsb.org/structure/1PN4))

## Programas e Bibliotecas

Programas

- R (Rscript), via conda r-base.
- AutoDock Vina 1.2.7: o executável do GitHub, renomeado para vina, em ~/bin.
- Open Babel (obabel): conda openbabel.
- Python 3.11: conda python=3.11.
- Meeko: pip install meeko (fornece mk_prepare_receptor.py e mk_prepare_ligand.py).
- PDB2PQR: pip install pdb2pqr.

Bibliotecas Python

- RDKit: conda rdkit.
- SciPy: conda scipy.
- NumPy: conda numpy.
- gemmi: conda gemmi.
- ProDy: conda prody.

Pacotes do R

- ggplot2: gráficos.
- dplyr: tabelas e resumos.
- tidyr: formato longo dos dados (pivot_longer).

## Script

O código abaixo reúne as etapas de processamento, integração,
clusterização, diagnóstico, anotação e geração das figuras descritas
neste README.

``` r
# ----------------------------- 1. PARÂMETROS ---------------------------------
PDB_ID        <- "1PN4"
REC_FILE      <- normalizePath("proteina.pdb")   # proteína limpa, cadeia A
LIG_FILE      <- normalizePath("ligante.pdb")    # HDC A1277
FLEX_RES      <- "A:187"   # Gln187 do PDB = Gln813 do artigo (H813Q); H-bond com a 3R-OH
FLEX_ATOMS    <- c("CB", "CG", "CD")   # átomos usados no RMSD da cadeia lateral

SCORING_FUNCS <- c("vina", "vinardo")   # 2 funções de escore (parte A)
SCORING_FLEX  <- "vina"                 # função usada na parte B
N_REPS        <- 5                      # repetições de cada docking
EXHAUST       <- 32                     # exhaustiveness (como na aula)
N_MODES       <- 10                     # poses guardadas (necessário p/ top 10)
BOX_SIZE      <- 30                     # Å (recalculado a partir do ligante)
CPU           <- 0                      # 0 = todos os núcleos
SEED_BASE     <- 1000                   # sementes: SEED_BASE + repetição
RMSD_CUTOFF   <- 2.0                    # Å, limiar de "pose correta"

WORKDIR <- "docking_1PN4"
dir.create(WORKDIR, showWarnings = FALSE)
setwd(WORKDIR)
for (d in c("dados", "resultados", "figuras")) dir.create(d, showWarnings = FALSE)

# ----------------------------- 2. FUNÇÕES AUXILIARES -------------------------
run <- function(cmd, args, log = NULL) {
  message("> ", cmd, " ", paste(args, collapse = " "))
  out <- suppressWarnings(system2(cmd, args, stdout = TRUE, stderr = TRUE))
  status <- attr(out, "status")
  if (!is.null(log)) writeLines(out, log)
  if (!is.null(status) && status != 0) {
    stop("Falha ao executar '", cmd, "':\n", paste(tail(out, 15), collapse = "\n"))
  }
  invisible(out)
}

need <- function(cmd) {
  if (Sys.which(cmd) == "") stop("Programa não encontrado no PATH: ", cmd)
}

# Lê linhas ATOM/HETATM de um PDB em data.frame (colunas fixas)
read_pdb_atoms <- function(path) {
  l <- readLines(path)
  l <- l[grepl("^(ATOM  |HETATM)", l)]
  l <- formatC(l, width = -80)  # completa até 80 colunas
  data.frame(
    record  = trimws(substr(l, 1, 6)),
    serial  = as.integer(substr(l, 7, 11)),
    name    = trimws(substr(l, 13, 16)),
    resname = trimws(substr(l, 18, 20)),
    chain   = trimws(substr(l, 22, 22)),
    resnum  = as.integer(substr(l, 23, 26)),
    x = as.numeric(substr(l, 31, 38)),
    y = as.numeric(substr(l, 39, 46)),
    z = as.numeric(substr(l, 47, 54)),
    line = l,
    stringsAsFactors = FALSE
  )
}

# Lê um PDBQT (de saída do Vina) com vários MODELs.
# Retorna lista de modelos: energia, átomos do ligante e átomos do resíduo flexível
read_pdbqt_models <- function(path) {
  l <- readLines(path)
  starts <- grep("^MODEL", l)
  ends   <- grep("^ENDMDL", l)
  if (length(starts) == 0) { starts <- 1; ends <- length(l) }
  lapply(seq_along(starts), function(i) {
    b <- l[starts[i]:ends[i]]
    e <- as.numeric(strsplit(trimws(sub("REMARK VINA RESULT:", "",
                                        b[grepl("REMARK VINA RESULT", b)][1])), "\\s+")[[1]][1])
    atom_idx <- which(grepl("^(ATOM  |HETATM)", b))
    res_b <- which(grepl("^BEGIN_RES", b)); res_e <- which(grepl("^END_RES", b))
    in_res <- rep(FALSE, length(b))
    if (length(res_b) > 0) for (k in seq_along(res_b)) in_res[res_b[k]:res_e[k]] <- TRUE
    parse_atoms <- function(idx) {
      if (length(idx) == 0) return(NULL)
      s <- formatC(b[idx], width = -80)
      data.frame(
        serial = as.integer(substr(s, 7, 11)),
        name   = trimws(substr(s, 13, 16)),
        x = as.numeric(substr(s, 31, 38)),
        y = as.numeric(substr(s, 39, 46)),
        z = as.numeric(substr(s, 47, 54)),
        type = trimws(substring(s, 78)),   # tipo de átomo AutoDock
        stringsAsFactors = FALSE
      )
    }
    list(energy = e,
         lig = parse_atoms(atom_idx[!in_res[atom_idx]]),
         res = parse_atoms(atom_idx[in_res[atom_idx]]))
  })
}

# RMSD sem superposição (as poses já estão no referencial do receptor),
# apenas átomos pesados, pareados pelo número de série do átomo no PDBQT.
# Obs.: não considera simetria molecular (RMSD "ingênuo", pode superestimar).
heavy <- function(df) df[!(df$type %in% c("H", "HD", "HS")), ]
rmsd_fixed <- function(a, ref) {
  a <- heavy(a); ref <- heavy(ref)
  a <- a[order(a$serial), ]; ref <- ref[order(ref$serial), ]
  stopifnot(nrow(a) == nrow(ref), all(a$serial == ref$serial))
  sqrt(mean((a$x - ref$x)^2 + (a$y - ref$y)^2 + (a$z - ref$z)^2))
}

# Converte um PDBQT de ligante flexível em rígido (sem torsões ativas):
# todos os átomos vão para ROOT, sem BRANCH, TORSDOF 0.
make_rigid_pdbqt <- function(flex_in, rigid_out) {
  l <- readLines(flex_in)
  at <- l[grepl("^(ATOM  |HETATM)", l)]
  writeLines(c("ROOT", at, "ENDROOT", "TORSDOF 0"), rigid_out)
}

# ----------------------------- 3. CHECAGEM DE PROGRAMAS ----------------------
for (p in c("vina", "mk_prepare_ligand.py", "mk_prepare_receptor.py", "obabel", "pdb2pqr")) need(p)

# ----------------------------- 4. ARQUIVOS LOCAIS ----------------------------
message("\n=== Usando arquivos locais ===")
rec_pdb <- file.path("dados", "receptor.pdb")
lig_pdb <- file.path("dados", "ligante_cristal.pdb")
lig_sdf <- file.path("dados", "ligante_cristal.sdf")
rec_h   <- file.path("dados", "receptorH.pdb")
stopifnot(file.copy(REC_FILE, rec_pdb, overwrite = TRUE),
          file.copy(LIG_FILE, lig_pdb, overwrite = TRUE))

lig_atoms <- read_pdb_atoms(lig_pdb)
lig_xyz   <- lig_atoms[!grepl("^H", lig_atoms$name), ]
box_center <- round(c(mean(lig_xyz$x), mean(lig_xyz$y), mean(lig_xyz$z)), 3)
ext <- max(apply(lig_xyz[, c("x", "y", "z")], 2, function(v) diff(range(v))))
BOX_SIZE <- min(40, max(22, ceiling(ext + 10)))
message("Extensão do ligante: ", round(ext, 1), " Å -> caixa ", BOX_SIZE, " Å")
message("Centro da caixa: ", paste(box_center, collapse = ", "))

# Hidrogênios no receptor (PDB2PQR, nomes AMBER compatíveis com o Meeko)
run("pdb2pqr", c("--ff=AMBER", "--ffout=AMBER", "--with-ph=7.0", "--keep-chain",
                 "--pdb-output", rec_h, rec_pdb, file.path("dados", "receptor.pqr")))
# Hidrogênios e cargas no ligante (pH 7,4); ligações vêm dos CONECT do PDB
run("obabel", c(lig_pdb, "-O", lig_sdf, "-h", "-p", "7.4"))

# ----------------------------- 5. PREPARAÇÃO PARA O VINA ---------------------
message("\n=== Preparação (Meeko) ===")
box_args <- c("--box_size", rep(BOX_SIZE, 3), "--box_center", box_center)

# Receptor totalmente rígido
run("mk_prepare_receptor.py",
    c("-i", rec_h, "-o", file.path("dados", "rec_rigido"), "-p", "-v", box_args))
# Receptor com Gln187 flexível (gera rec_flex_rigid.pdbqt e rec_flex_flex.pdbqt)
run("mk_prepare_receptor.py",
    c("-i", rec_h, "-o", file.path("dados", "rec_flex"), "-p", "-v", box_args,
      "-f", FLEX_RES, "-a"))

# Ligante flexível e ligante rígido
lig_flex  <- file.path("dados", "ligante_flex.pdbqt")
lig_rigid <- file.path("dados", "ligante_rigido.pdbqt")
run("mk_prepare_ligand.py", c("-i", lig_sdf, "-o", lig_flex))
make_rigid_pdbqt(lig_flex, lig_rigid)

# Arquivo de caixa
box_txt <- file.path("dados", "caixa.txt")
writeLines(c(paste0("center_x = ", box_center[1]),
             paste0("center_y = ", box_center[2]),
             paste0("center_z = ", box_center[3]),
             paste0("size_x = ", BOX_SIZE),
             paste0("size_y = ", BOX_SIZE),
             paste0("size_z = ", BOX_SIZE)), box_txt)

# Referência cristalográfica (átomos pesados do ligante, mesma numeração do PDBQT)
ref_lig <- read_pdbqt_models(lig_flex)[[1]]$lig
# Cadeia lateral da Gln187 no cristal (para comparar com a pose flexível)
ref_res <- read_pdbqt_models(file.path("dados", "rec_flex_flex.pdbqt"))[[1]]$res
ref_res <- ref_res[ref_res$name %in% FLEX_ATOMS, ]

# ----------------------------- 6. DOCKING (LOOPS) ----------------------------
message("\n=== Docking ===")
# Desenho: cada linha = um conjunto de docking
design <- bind_rows(
  expand.grid(scoring = SCORING_FUNCS, ligante = c("rígido", "flexível"),
              receptor = "rígido", stringsAsFactors = FALSE),
  data.frame(scoring = SCORING_FLEX, ligante = "flexível",
             receptor = "Gln187 flexível", stringsAsFactors = FALSE)
)

results <- list()
for (i in seq_len(nrow(design))) {
  sc <- design$scoring[i]; lg <- design$ligante[i]; rc <- design$receptor[i]
  tag <- paste(sc, ifelse(lg == "rígido", "ligRigido", "ligFlex"),
               ifelse(rc == "rígido", "recRigido", "recFlexGln187"), sep = "_")
  lig_file <- if (lg == "rígido") lig_rigid else lig_flex

  for (rep in seq_len(N_REPS)) {
    out_file <- file.path("resultados", sprintf("%s_rep%d_out.pdbqt", tag, rep))
    args <- c("--ligand", lig_file, "--config", box_txt,
              "--scoring", sc, "--exhaustiveness", EXHAUST,
              "--num_modes", N_MODES, "--energy_range", 99,
              "--cpu", CPU, "--seed", SEED_BASE + rep, "--out", out_file)
    if (rc == "rígido") {
      args <- c("--receptor", file.path("dados", "rec_rigido.pdbqt"), args)
    } else {
      args <- c("--receptor", file.path("dados", "rec_flex_rigid.pdbqt"),
                "--flex", file.path("dados", "rec_flex_flex.pdbqt"), args)
    }
    run("vina", args, log = file.path("resultados", sprintf("%s_rep%d.log", tag, rep)))

    # --------------- análise de cada repetição ---------------
    mods <- read_pdbqt_models(out_file)
    rmsd <- sapply(mods, function(m) rmsd_fixed(m$lig, ref_lig))
    rmsd_thr <- sapply(mods, function(m) {
      if (is.null(m$res)) return(NA_real_)
      r <- m$res[m$res$name %in% FLEX_ATOMS, ]
      rmsd_fixed(transform(r, type = "C"), transform(ref_res, type = "C"))
    })
    results[[length(results) + 1]] <- data.frame(
      scoring = sc, ligante = lg, receptor = rc, rep = rep,
      rank = seq_along(mods),
      energia = sapply(mods, `[[`, "energy"),
      rmsd = rmsd, rmsd_Gln187 = rmsd_thr
    )
  }
}
res <- bind_rows(results)
res$condicao <- paste0(res$scoring, " | lig. ", res$ligante, " | rec. ", res$receptor)
write.csv(res, "resultados/todas_as_poses.csv", row.names = FALSE)

# ----------------------------- 7. ANÁLISE ------------------------------------
message("\n=== Análise ===")

# 7.1 Para cada repetição: rank (por energia) da pose de menor RMSD
best <- res %>%
  group_by(condicao, scoring, ligante, receptor, rep) %>%
  summarise(
    rank_menor_rmsd = rank[which.min(rmsd)],
    menor_rmsd      = min(rmsd),
    rmsd_top1       = rmsd[rank == 1],
    energia_top1    = energia[rank == 1],
    .groups = "drop"
  ) %>%
  mutate(top1  = rank_menor_rmsd <= 1,
         top5  = rank_menor_rmsd <= 5,
         top10 = rank_menor_rmsd <= 10)
write.csv(best, "resultados/resumo_por_repeticao.csv", row.names = FALSE)

# 7.2 Quantas vezes (de N_REPS) a pose de menor RMSD ficou em top 1/5/10
acertos <- best %>%
  group_by(condicao, scoring, ligante, receptor) %>%
  summarise(top1 = sum(top1), top5 = sum(top5), top10 = sum(top10),
            rmsd_top1_medio  = mean(rmsd_top1),
            rmsd_top1_dp     = sd(rmsd_top1),
            menor_rmsd_medio = mean(menor_rmsd),
            energia_top1_media = mean(energia_top1),
            energia_top1_dp    = sd(energia_top1),
            top1_abaixo_cutoff = sum(rmsd_top1 <= RMSD_CUTOFF),
            .groups = "drop")
write.csv(acertos, "resultados/acertos_top_n.csv", row.names = FALSE)
print(as.data.frame(acertos), digits = 3)

# 7.3 Gráfico principal: acertos em top 1 / top 5 / top 10
acertos_long <- acertos %>%
  pivot_longer(c(top1, top5, top10), names_to = "top", values_to = "n") %>%
  mutate(top = factor(top, levels = c("top1", "top5", "top10"),
                      labels = c("Top 1", "Top 5", "Top 10")))

p1 <- ggplot(acertos_long, aes(x = top, y = n, fill = scoring)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.7, colour = "grey20") +
  geom_text(aes(label = n), position = position_dodge(width = 0.8), vjust = -0.4, size = 3.5) +
  facet_wrap(~ paste0("Lig. ", ligante, " | Rec. ", receptor)) +
  scale_y_continuous(breaks = 0:N_REPS, limits = c(0, N_REPS + 0.6)) +
  scale_fill_brewer(palette = "Set2", name = "Função de escore") +
  labs(title = paste0("Redocking da HDC na hidratase 2 de C. tropicalis (", PDB_ID, ")"),
       subtitle = "Repetições em que a pose de menor RMSD estava entre as N melhores por energia",
       x = NULL, y = paste0("Nº de repetições (de ", N_REPS, ")")) +
  theme_bw(base_size = 12) + theme(legend.position = "bottom")
ggsave("figuras/acertos_top_n.png", p1, width = 9, height = 6, dpi = 300)

# 7.4 Energia vs RMSD de todas as poses (cada ponto = 1 pose)
p2 <- ggplot(res, aes(x = rmsd, y = energia, colour = factor(rank <= 1, labels = c("rank 2-10", "rank 1")))) +
  geom_point(alpha = 0.7, size = 1.8) +
  geom_vline(xintercept = RMSD_CUTOFF, linetype = "dashed") +
  facet_wrap(~ condicao, ncol = 2) +
  scale_colour_manual(values = c("grey60", "firebrick"), name = NULL) +
  labs(title = "Energia de ligação x RMSD (todas as poses, 5 repetições)",
       x = "RMSD vs ligante cristalográfico (Å)", y = "Energia de ligação (kcal/mol)") +
  theme_bw(base_size = 11) + theme(legend.position = "bottom")
ggsave("figuras/energia_vs_rmsd.png", p2, width = 10, height = 9, dpi = 300)

# 7.5 RMSD da pose top 1 por condição (variação entre as 5 repetições)
p3 <- ggplot(best, aes(x = condicao, y = rmsd_top1, fill = scoring)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.7) +
  geom_jitter(width = 0.1, size = 2) +
  geom_hline(yintercept = RMSD_CUTOFF, linetype = "dashed") +
  scale_fill_brewer(palette = "Set2", name = "Função de escore") +
  labs(title = "RMSD da pose top 1 (menor energia)",
       x = NULL, y = "RMSD (Å)") +
  theme_bw(base_size = 11) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1), legend.position = "bottom")
ggsave("figuras/rmsd_top1.png", p3, width = 9, height = 6, dpi = 300)

# 7.6 Energia da pose top 1 por condição
p4 <- ggplot(best, aes(x = condicao, y = energia_top1, fill = scoring)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.7) +
  geom_jitter(width = 0.1, size = 2) +
  scale_fill_brewer(palette = "Set2", name = "Função de escore") +
  labs(title = "Energia de ligação da pose top 1", x = NULL,
       y = "Energia (kcal/mol)") +
  theme_bw(base_size = 11) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1), legend.position = "bottom")
ggsave("figuras/energia_top1.png", p4, width = 9, height = 6, dpi = 300)

# 7.7 Parte B: comparação com e sem Gln187 flexível (mesma função de escore)
cmp <- best %>% filter(scoring == SCORING_FLEX, ligante == "flexível")
p5 <- ggplot(cmp, aes(x = receptor, y = rmsd_top1, fill = receptor)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.7) +
  geom_jitter(width = 0.1, size = 2.2) +
  geom_hline(yintercept = RMSD_CUTOFF, linetype = "dashed") +
  scale_fill_brewer(palette = "Set1", guide = "none") +
  labs(title = paste0("Efeito da flexibilidade da Gln187 (escore ", SCORING_FLEX, ")"),
       subtitle = "Ligante flexível; RMSD da pose top 1",
       x = NULL, y = "RMSD (Å)") +
  theme_bw(base_size = 12)
ggsave("figuras/efeito_gln187_flexivel.png", p5, width = 6, height = 5, dpi = 300)

# Teste não paramétrico simples (n = 5 por grupo; interpretar com cautela)
a <- cmp$rmsd_top1[cmp$receptor == "rígido"]
b <- cmp$rmsd_top1[cmp$receptor == "Gln187 flexível"]
wt <- wilcox.test(a, b, exact = FALSE)
message(sprintf("Gln187 rígida: RMSD top1 = %.2f ± %.2f Å | flexível: %.2f ± %.2f Å | Wilcoxon p = %.3f",
                mean(a), sd(a), mean(b), sd(b), wt$p.value))

# RMSD da cadeia lateral da Gln187 (CB, CG, CD) em relação ao cristal, pose top 1
thr <- res %>% filter(receptor == "Gln187 flexível", rank == 1) %>%
  select(rep, rmsd, energia, rmsd_Gln187)
write.csv(thr, "resultados/gln187_top1.csv", row.names = FALSE)
print(thr)
```
