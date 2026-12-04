#Identify the PODOCYTE clusters (Cluster 3 = ADULT and Cluster 12 = Precursor):
#Own markers
DotPlot(EB, features = c("NPHS1", "NPHS2", "PODXL", "SYNPO", "WT1", "SOST", "MAFB"))
#Markers human healthy kidney: epithelia
DotPlot(EB, features = c("PTPRQ", "PTPRO", "CLIC5", "NPHS2", "AC092813.2", "ST6GALNAC3", "ATP10A", "NTNG1", "PLA2R1", "FYN", "CTGF", "LINC02149", "SRGAP2C", "PLCE1", "ALS2CL", "KIRREL1", "PODXL", "CDC42EP3", "CDC14A", "SRGAP2B"), col.min = 0) + RotatedAxis()
#Markers human healthy kidney complete
DotPlot(EB, features = c("NTNG1", "CLIC5", "NPHS1", "FMN2", "NPHS2", "ADAMTS19", "TARID", "ATP10A", "AC092813.2", "CR1", "ZNF804A", "WT1", "ALS2CL", "NFASC", "PCOLCE2", "ARHGEF26", "LINC02149", "FGF1", "WDR49", "AC244021.1"), col.min = 0) + RotatedAxis()
#Markers human kidney fetal
DotPlot(EB, features = c("MAFB", "SOST", "AIF1", "PODXL", "PTPRO", "TNNI1", "MXRA8", "SPINT2", "TPPP3", "TCF21", "MME", "NPHS2", "WT1", "MPP5", "THSD7A", "BST2", "S100A6", "OLFM3", "MYL9", "BCAM"), col.min = 0) + RotatedAxis()

#Identify the PROXIMAL TUBULE/LOOP OF HENLE clusters (Cluster 11):
#PT markers in organoid volgens article in ppt
DotPlot(EB, features = c("LRP2", "AFP", "FGB", "NEFL", "GATA3", "CD24", "PROM1", "SPP1", "CUBN", "LTL"))
#Humphreys Morizane organoids PT1
DotPlot(EB, features = c("SPP1", "AFP", "EPCAM", "FGB", "PAX8", "CD24", "C14orf105", "DCDC2", "DPP4", "GNG11", "FLRT3", "CLU", "ATP1B1", "UGT2B7", "LDHB", "MPC2", "EMX2", "ACAA2", "FXYD2", "HOOK1")) + RotatedAxis()
#Humphreys Morizane organoids PT2
DotPlot(EB, features = c("MT1G", "MT1H", "MT2A", "MT1E", "MT1F", "MT1X", "AFP", "FGB", "MT1HL1", "SMIM24", "APOA1", "APOE", "MT1M", "FLRT3", "SLC3A1", "TMEM176A", "UGT3A1", "ALDH1A1", "CLU", "DPP4"))
#Humphreys Takasato organoids PT1
DotPlot(EB, features = c("SPP1", "FLRT3", "FGB", "CLU", "DCDC2", "ANXA4", "GLYATL1", "DPP4", "SMIM24", "ATP1B1", "ASRGL1", "HOOK1", "C14orf105", "EMX2", "PAX8", "MPC2", "CD24", "LINC01781", "CEBPD", "UGT3A1"))
#Humphreys Takasato organoids PT2
DotPlot(EB, features = c("MT1G", "MT1H", "MT1E", "MT2A", "MT1X", "AFP", "MT1F", "FGB", "DAB2", "UGT3A1", "APOM", "SMIM24", "SLC34A1", "CUBN", "LINC01781", "TMEM176A", "GLYATL1", "SLC3A1", "GATM", "GIPC2"))
#Loop of Henle Takasato
DotPlot(EB, features = c("PCSK1", "MMP7", "WFDC2", "DKK1", "POU3F3", "LINC01158", "EPCAM", "SAT1", "PLEKHA1", "MECOM", "GNG11", "CLDN1", "ITGA2", "KRT19", "DCDC2", "EMX2", "CLDN4", "GSTP1", "IGFBP7", "PAX2"))

#Identify the DISTAL TUBULE/COLLECTING DUCT clusters (Cluster 10):
DotPlot(EB, features = c("GATA3", "LIN7A", "CAMK2N1", "CDH1", "SLC8A1", "TRPM6"))

#Identify the NEURON clusters (Cluster 9):
#Artikel Little Glia
DotPlot(EB, features = c("AP1S2", "TTHY1", "FABP7", "SOX2", "MSX1", "PCSK1N"))
#Neuron/glial Phipson
DotPlot(EB, features = c("AP1S2", "FABP7", "TTYH1", "SOX2", "NTRK2", "MSX1", "TUBB2B", "PCSK1N", "PENK", "RFX4", "DMD", "LYPD1", "RSPO3", "PTN", "NLRP1", "LY6H", "SAT1", "ATP1B1", "TPBG", "CDH6"))

#Identify LOOP PROGENITORS clusters (Cluster 8)
#Proliferating state
DotPlot(EB, features = c("UBE2C", "TOP2A", "MKI67", "CENPF"))
#Loop progenitor Takasato
DotPlot(EB, features = c("CCNB1", "TOP2A", "PRC1", "UBE2C", "DLGAP5", "PIF1", "TPX2", "CEP55", "MKI67", "HMMR", "BUB1", "ECT2", "CENPF", "PTTG1", "CDC20", "NUSAP1", "HMGB2", "NUF2", "CDCA8", "KIF23"))

#Identify TUBULE PT/DT/LH clusters (Cluster 1)
DotPlot(EB, features = c("MECOM", "CXCL12", "USH1C", "COL2A1", "CYP1B1", "COL9A2"))

#Identify STROMA clusters (Cluster 0, 2)
#Artikel Little Stroma
DotPlot(EB, features = c("DCN", "COL1A1", "LUM", "IGF1", "POSTN", "SFRP2", "COL1A2", "OGN"))
#Mesencyme 2 Takasato
DotPlot(EB, features = c("COL3A1", "LGALS1", "LRRC17", "IGFBP5", "IGF1", "DCN", "POSTN", "COL1A2", "NRK", "COL6A3", "CDH11", "ALX1", "ALDH1A2", "COL1A1", "ISLR", "THY1", "EDNRA", "OLFML3", "CXCL12", "WNT5A"))
#Mesangium Wu and Uchimura
DotPlot(EB, features = c("CARMN", "EBF1", "PDGFRB", "NTRK3", "ITGA8", "SYNPO2", "ADIRF", "LMOD1", "MYOCD", "MICAL2", "DAAM2", "ADCY3", "MEIS2", "COL25A1", "DGKG", "CPED1", "KALRN", "TMTC1", "RBMS3", "NOTCH3"))
#Mesangium Muto and Wilson
DotPlot(EB, features = c("TMEM131L", "ITGA8", "EBF1", "NTRK3", "MEIS2", "CALD1", "MYH11", "ATP10A", "PDE3A", "CACNA1C", "PRKG1", "SLIT3", "TMTC1", "COL25A1", "PIP5K1B", "SPARCL1", "NR2F2-AS1", "HPSE2", "ROBO1", "ROBO2"))

#Pluripotency
DotPlot(EB, features = c("POU5F1", "L1TD1", "SSEA4", "NANOG"))
#Mesodermal
DotPlot(EB, features = c("DKL1", "HOXB9", "HOXD1", "HOXC8"))
#Pericyte
DotPlot(EB, features = c("BGN", "CALD1", "COL6A2", "SPARC", "MCAM", "MYH11"))
