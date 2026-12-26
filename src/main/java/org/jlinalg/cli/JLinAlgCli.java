/*
 * Copyright (C) 2026 JLinAlg contributors
 * SPDX-License-Identifier: GPL-3.0-or-later
 */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.util.Arrays;

/** Executable, bounded-memory statistical association command line. */
public final class JLinAlgCli {
    private JLinAlgCli() { }

    public static void main(String[] arguments) {
        int status = run(arguments);
        if (status != 0) System.exit(status);
    }

    static int run(String[] arguments) {
        return run(arguments, System.out, System.err);
    }

    static int run(String[] arguments, PrintStream output,
            PrintStream errorOutput) {
        try {
            if (arguments.length > 0 && arguments[0].equals("combat-native"))
                return ComBatNativeCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("flashpca-tools"))
                return FlashpcaToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("matrixeqtl-native"))
                return MatrixEqtlNativeCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("study"))
                return StudyCli.run(Arrays.copyOfRange(
                    arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("smr-screen"))
                return SmrScreen.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("graftm"))
                return GraftMCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("vina"))
                return VinaCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("metal-native"))
                return MetalNative.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("remeta"))
                return RemetaMerge.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("susie-tools"))
                return SusieWorkflowCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("scanpy-tools"))
                return ScanpyWorkflowCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("enrichr-tools"))
                return EnrichrWorkflowCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("gprofiler-tools"))
                return GprofilerWorkflowCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 1 && arguments[0].equals("fusion-tools")) {
                if (arguments[1].equals("coloc"))
                    return FusionColoc.run(Arrays.copyOfRange(arguments, 2, arguments.length), output, errorOutput);
                if (arguments.length == 2 && arguments[1].equals("--help"))
                    output.println("fusion-tools coloc --help    Native association and COLOC for matched FUSION models");
            }
            if (arguments.length > 0 && arguments[0].equals("fusion-tools"))
                return FusionWorkflowCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("smartpca-tools"))
                return SmartpcaCommandCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("scenic-tools"))
                return ScenicToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("scenicplus-tools"))
                return ScenicPlusCommandCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("impute-tools"))
                return ImputeToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("fastqtl-tools"))
                return FastqtlToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("prsice-tools"))
                return PrsiceToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("genomicsem-tools"))
                return GenomicsemToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("genomicsem-prep"))
                return GenomicsemPrepToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("flowjo-tools"))
                return FlowJoToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("mrpresso-tools"))
                return MrPressoToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("squidpy-tools"))
                return SquidpyWorkflowCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("gseapy-native"))
                return GseapyNativeCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("nextflow-tools"))
                return NextflowToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("snakemake-tools"))
                return SnakemakeToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("snpeff-tools"))
                return SnpEffWorkflowCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("ldak-tools"))
                return LdakWorkflowCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("ldsc-tools"))
                return LdscToolsCli.run(Arrays.copyOfRange(arguments,1,arguments.length),output,errorOutput);
            if (arguments.length > 0 && arguments[0].equals("posthoc-tools"))
                return PosthocToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("salmon-tools"))
                return SalmonToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("sambamba-tools"))
                return SambambaStreamingWorkflowCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("ldpred2-tools"))
                return LdPred2WorkflowCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("pops-tools"))
                return PopsWorkflowCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("pops-original-tools"))
                return PopsOriginalCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("tomtom-tools"))
                return TomtomToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("crumblr"))
                return CrumblrCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("dreamlet"))
                return DreamletCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("variance-partition"))
                return VariancePartitionCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("prophet"))
                return ProphetCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("metaboanalyst"))
                return MetaboAnalystCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("seqminer2"))
                return Seqminer2Cli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("seqminer-tss"))
                return SeqMinerTssCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("staar"))
                return StaarCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("metastaar"))
                return MetaStaarCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("polyfun"))
                return PolyfunCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("tradeseq"))
                return TradeSeqCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("sesame-array"))
                return SesameArrayCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("strobealign"))
                return StrobealignCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("nanopore-qscore"))
                return NanoporeQscoreCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("cause-mr"))
                return CauseMrCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("scds"))
                return ScdsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("great"))
                return GreatCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("prscsx"))
                return PrsCsxCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("rseqc"))
                return RseqcCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("pybigwig"))
                return PyBigWigCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("dexseq"))
                return DexSeqCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("eqtl-enrichment"))
                return EqtlEnrichmentCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("allelic-series"))
                return AllelicSeriesCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("ashr"))
                return AshrCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("gsa-mixer"))
                return GsaMixerCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("mixer"))
                return MixerCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("ewce"))
                return EwceCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("magma-celltyping"))
                return MagmaCelltypingCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("bridgeprs"))
                return BridgePrsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("meta-saige"))
                return MetaSaigeCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("megahit"))
                return MegaHitCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("metabat2"))
                return MetaBatCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("drep"))
                return DrepCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("finestructure"))
                return FineStructureCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("admixtools2"))
                return AdmixTools2Cli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("admixtools"))
                return AdmixToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && (arguments[0].equals("haplogrep") || arguments[0].equals("haplogrep2")))
                return HaploGrepCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("tracer"))
                return TracerCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("beast2"))
                return Beast2Cli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("treeannotator"))
                return TreeAnnotatorCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("lovd"))
                return LovdCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("deepripe"))
                return DeepRipeCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("colabfold"))
                return ColabfoldCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("washu"))
                return WashuCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("saw"))
                return SawCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("cibersortx"))
                return CibersortxCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("ggtree"))
                return GgtreeCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("ggraph"))
                return GgraphCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("snpad"))
                return SnpAdCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("ampliconseq"))
                return AmpliconSeqCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("ampliconarchitect"))
                return AmpliconArchitectCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("hdp"))
                return HdpCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("intogen"))
                return IntogenCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("warp-exome"))
                return WarpExomeCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("nanoseq"))
                return NanoSeqCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("maps"))
                return MapsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("gtex-pipeline"))
                return GtexPipelineCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("yak"))
                return YakCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("snapatac"))
                return SnapAtacCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("snapatac2"))
                return SnapAtac2Cli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("seak"))
                return SeakCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("deeprvat"))
                return DeepRvatCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("sccoda"))
                return SccodaCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("souporcell"))
                return SouporcellCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("cellect"))
                return CellectCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("phewas"))
                return PhewasMapCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("gviz"))
                return GvizCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("msstats"))
                return MsstatsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("sce2g"))
                return Sce2gCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("vardict"))
                return VarDictCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("mosdepth"))
                return MosdepthCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("cellex"))
                return CellexCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("isotwas"))
                return IsoTwasCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("igraph"))
                return IgraphCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("msigdbr"))
                return MsigdbrCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("ancibd"))
                return AncIbdCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("gistic"))
                return GisticCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("plotsr"))
                return PlotsrCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("kin"))
                return KinCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("fgbio"))
                return FgbioCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("omnipath"))
                return OmniPathCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("mapmycells"))
                return MapMyCellsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("gwas-e2g-benchmark"))
                return GwasE2gBenchmarkCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("intervene"))
                return InterveneCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("pycistopic"))
                return PyCisTopicCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("cellprofiler"))
                return CellProfilerCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("schicluster"))
                return ScHiClusterCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("fasttree"))
                return FastTreeCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("biostrings"))
                return BiostringsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("bsgenome"))
                return BsgenomeCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("bigwig-to-wig"))
                return BigWigToWigCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("bigwig-tools"))
                return BigWigToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("stringtie-tools"))
                return StringTieToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("chromvar-tools"))
                return ChromVarToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("gcta-tools"))
                return GctaWorkflowCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("acat-tools"))
                return AcatToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("qtltools-tools"))
                return QtltoolsWorkflowCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("broad-gsea-tools"))
                return BroadGseaWorkflowCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("twosamplemr-tools"))
                return TwoSampleMrToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("peer-tools"))
                return PeerWorkflowCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("limma-tools"))
                return LimmaWorkflowCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("sva-tools"))
                return SvaWorkflowCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("wgcna-tools"))
                return WgcnaToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("vep-tools"))
                return VepToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("cadd-tools"))
                return CaddToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("cadd-prediction-tools"))
                return CaddPredictionCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("spliceai-tools"))
                return SpliceAiToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("tensorqtl-tools"))
                return TensorQtlWorkflowCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("skat-tools"))
                return SkatWorkflowCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("genomicranges-tools"))
                return GenomicRangesToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("edger-tools"))
                return EdgeRWorkflowCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("edger-normalize"))
                return EdgeRNormalizationCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("deseq2-tools"))
                return Deseq2InferenceCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("deseq2-normalize"))
                return Deseq2NormalizationCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("signac-tools"))
                return SignacToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("htseq-tools"))
                return HtseqToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("meme-tools"))
                return MemeToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("chipseeker-tools"))
                return ChipSeekerToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("monocle-tools"))
                return MonocleToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("nfcore-tools"))
                return NfcoreToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("nfcore-hic210-tools"))
                return NfcoreHic210ToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("pbmm2-tools"))
                return Pbmm2ToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("nfcore-validation-tools"))
                return NfcoreValidationToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("rmats-results"))
                return RmatsResultsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("gemma-tools"))
                return GemmaToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("metaxcan-tools"))
                return MetaxcanToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("iq-tools"))
                return IqToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("spectral-library-annotations"))
                return SpectralAnnotationCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("diffbind-tools"))
                return DiffbindToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("ascat-tools"))
                return AscatToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("rfmix-tools"))
                return RfmixToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("hornet-alleles"))
                return HornetAllelesCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("wasp-tools"))
                return WaspToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("popcorn-tools"))
                return PopcornToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("graphtyper-tools"))
                return GraphtyperToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("velocyto-tools"))
                return VelocytoToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("ascat-objective"))
                return AscatObjectiveCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("merqury-tools"))
                return MerquryToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("allcools-region-quantify"))
                return AllcoolsRegionCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("allcools-posterior"))
                return AllcoolsPosteriorCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("contact-insulation"))
                return ContactInsulationCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("diann-tools"))
                return DiannToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("crossmap-tools"))
                return CrossmapToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            if (arguments.length > 0 && arguments[0].equals("cytometry-tools"))
                return CytometryGateCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
            ProjectConfiguration.Resolved config = ProjectConfiguration.resolve(arguments,
                java.nio.file.Path.of("").toAbsolutePath(), java.nio.file.Path.of(System.getProperty("user.home")));
            arguments = config.arguments();
            if (arguments.length == 1 && arguments[0].equals("config")) {
                output.print(new org.yaml.snakeyaml.Yaml().dump(config.provenance()));
                return 0;
            }
            java.nio.file.Path record = null;
            boolean auditConfig = !((java.util.List<?>)config.provenance().get("sources")).isEmpty()
                || arguments.length>0 && java.util.Set.of("single-cell","spatial","network","variant-db","variant-annotate","variant-consequence","variant-score").contains(arguments[0]);
            if (auditConfig && !Arrays.asList(arguments).contains("--help")) {
                for (int i=0;i+1<arguments.length;i++) if(arguments[i].equals("--out"))
                    record=java.nio.file.Path.of(arguments[i+1]+".config.yaml");
            }
            // Existing commands retain their overwrite semantics; configuration never overwrites inputs.
            if(record!=null && Files.exists(record) && !Arrays.asList(arguments).contains("--overwrite"))
                throw new IOException("Configuration output already exists: "+record);
            if(record!=null && Files.exists(record)) for(Object source:(java.util.List<?>)config.provenance().get("sources")) {
                String path=String.valueOf(((java.util.Map<?,?>)source).get("path"));
                if(Files.isSameFile(record,java.nio.file.Path.of(path)))
                    throw new IOException("Configuration output aliases a source configuration");
            }
            if(record!=null) for(String value:arguments) {
                if(value.startsWith("--"))continue;
                try { if(Files.exists(record) && Files.exists(java.nio.file.Path.of(value))
                        && Files.isSameFile(record,java.nio.file.Path.of(value)))
                    throw new IOException("Configuration output aliases an input"); }
                catch(java.nio.file.InvalidPathException ignored) { }
            }
            int status = runConfigured(arguments,output,errorOutput);
            if(status==0 && record!=null) {
                Files.createDirectories(record.toAbsolutePath().getParent());
                Files.writeString(record,new org.yaml.snakeyaml.Yaml().dump(config.provenance()));
            }
            return status;
        } catch (IOException | RuntimeException exception) {
            errorOutput.println("jlinalg: "+exception.getMessage()); return 2;
        }
    }

    private static int runConfigured(String[] arguments, PrintStream output, PrintStream errorOutput) {
        boolean archrConsensus = arguments.length > 1 && arguments[0].equals("archr")
                && arguments[1].equals("reproducible-peaks");
        boolean loupeExport = arguments.length > 1 && arguments[0].equals("loupe-tools")
                && (arguments[1].equals("prepare") || arguments[1].equals("export"));
        if (arguments.length > 0 && (CliRunLogging.accepts(arguments[0]) || archrConsensus || loupeExport))
            return CliRunLogging.run(arguments, errorOutput,
                forwarded -> dispatch(forwarded, output, errorOutput));
        return dispatch(arguments, output, errorOutput);
    }

    private static int dispatch(String[] arguments, PrintStream output,
            PrintStream errorOutput) {
        if (arguments.length > 0 && arguments[0].equals("tangram"))
            return TangramCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("rctd"))
            return RctdCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("infercnv"))
            return InferCnvCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("gsva-score"))
            return GsvaScoreCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("signature-score"))
            return SignatureScoreCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("intervals"))
            return GenomicIntervalCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("scvi-tools"))
            return ScviToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("scarches-transfer"))
            return ScarchesTransferCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("column-normality"))
            return ColumnNormalityCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("rsem-tools"))
            return RsemToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("cell-embed"))
            return CellEmbeddingCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("sequence-qc"))
            return SequenceToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("sequence-tools"))
            return SequenceUtilsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("lava"))
            return LavaCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("methyldackel"))
            return MethylDackelCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("metilene"))
            return MetileneCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("ciri"))
            return CiriCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("star-fusion"))
            return StarFusionCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("isoquant"))
            return IsoquantCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("ribowaltz"))
            return RibowaltzCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("nichenet"))
            return NichenetCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("lcv"))
            return LcvCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("tissue"))
            return TissueCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("spage"))
            return SpageCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("popv"))
            return PopvCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("sccomp"))
            return SccompCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("numbat"))
            return NumbatCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("reviewer"))
            return ReViewerCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("re2c"))
            return Re2cCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("expansionhunter-denovo"))
            return ExpansionHunterDenovoCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("expansionhunter"))
            return ExpansionHunterCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("manta"))
            return MantaCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("delly"))
            return DellyCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("vest4"))
            return Vest4Cli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("bayesdel"))
            return BayesDelCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("seaborn"))
            return SeabornCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("bwa-meth"))
            return BwaMethCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("majiqtl"))
            return MajiqtlCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("liftover-r"))
            return RTrackLiftCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("moscovery"))
            return MoscoverCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("ltpi"))
            return LtpiCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("magic"))
            return MagicCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("scdist"))
            return ScDistCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("dragen"))
            return DragenCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("fragpipe"))
            return FragPipeCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("saintexpress"))
            return SaintExpressCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("rann"))
            return RannCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("ballgown"))
            return BallgownCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("annotationhub"))
            return AnnotationHubCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("biocgenerics"))
            return BiocGenericsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("biocfilecache"))
            return BiocFileCacheCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("kernelshap"))
            return KernelShapCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("fame"))
            return FameCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("sme"))
            return SmeCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("mvmapit"))
            return MvmapitCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("bigwig-merge"))
            return BigWigMergeCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("bamscale"))
            return BamscaleCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("macs3"))
            return Macs3Cli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("biobambam2"))
            return Biobambam2Cli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("dupradar"))
            return DupRadarCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("bowtie1"))
            return Bowtie1Cli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("ataqv"))
            return AtaqvCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("fit-hichip"))
            return FitHiChIPCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("imaris"))
            return ImarisCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("matlab"))
            return MatlabCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("cbioportal"))
            return CbioportalCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("macs2"))
            return Macs2Cli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("ldlink"))
            return LdlinkCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("ldlinkr"))
            return LdlinkrCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("genomestudio"))
            return GenomeStudioCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("logistf"))
            return LogistfCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("glmnet"))
            return GlmnetCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("hyprcoloc"))
            return HyprcolocCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("ukbnmr"))
            return UkbnmrCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("locuszoom"))
            return LocusZoomCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("ampliconclassifier"))
            return AmpliconClassifierCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("cellpose"))
            return CellposeCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("freebayes"))
            return FreeBayesCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("genabel"))
            return GenabelOriginal.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("haploview"))
            return HaploviewCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("david"))
            return DavidCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("oncokb"))
            return OncoKbCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("phm"))
            return PhmCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("peacok"))
            return PeacokCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("ccgwas"))
            return CcGwasCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("verifybamid2"))
            return VerifyBamId2Cli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("verifybamid"))
            return VerifyBamIdCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("emmax"))
            return EmmaxCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("iranges"))
            return IRangesCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("growth-models"))
            return GrowthModelsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("robust-eqtl"))
            return RobustEqtlCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("rmpfr"))
            return RmpfrCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("deepvariant"))
            return DeepVariantCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("macsiqview"))
            return MacsiqViewCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("msmc"))
            return MsmcOriginal.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("poplddecay"))
            return PopLdDecayCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("demultiplex2"))
            return Demultiplex2Cli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("dropest"))
            return DropEstOriginal.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("gaston"))
            return GastonCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("genorm"))
            return GeNormFamily.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("geomxtools"))
            return GeomxCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("gepia2"))
            return Gepia2Cli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("hapcon"))
            return HapconCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("hapgen2"))
            return Hapgen2Original.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("lcmlkin"))
            return LcmlkinOriginal.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("ldblockshow"))
            return LdBlockShowOriginal.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("metasoft"))
            return MetasoftCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("msprime"))
            return MsprimeCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("oncoscore"))
            return OncoScoreCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("pesca"))
            return PescaCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("scater"))
            return ScaterCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("scikit-allel"))
            return ScikitAllelCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("semopy"))
            return SemopyCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("xena"))
            return XenaCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("vcffilter"))
            return VcfFilterOriginal.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("vistoseg"))
            return VistosegCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("macs-iq-view"))
            return MacsiqViewCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("pascal"))
            return PascalCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("gpu-coloc"))
            return GpuColocCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("mr-link-2"))
            return MrLink2Cli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("mrlocus"))
            return MrLocusCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("megaprs"))
            return MegaPrsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("hornet"))
            return HornetRemapCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("xpclr"))
            return XpClrCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("ape"))
            return ApeCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("bedops"))
            return BedopsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("phylip"))
            return PhylipCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("psmc"))
            return PsmcCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("selscan"))
            return SelscanOriginal.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("tassel"))
            return TasselCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("treemix"))
            return TreeMixCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("tskibd"))
            return TskibdCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("hornet-remap"))
            return HornetRemapCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("brainxcan"))
            return BrainXcanCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("plsrglm"))
            return PlsRglmCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("prsmix"))
            return PrsMixCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("gem-gwas"))
            return GemGwasCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("consensusclusterplus"))
            return ConsensusClusterPlusCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("qctool"))
            return QctoolCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("term-network"))
            return TermNetwork.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("missense-votes"))
            return MissenseVotes.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("revel"))
            return RevelAnalysis.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("refgene"))
            return RefGeneRegions.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("italk"))
            return ItalkCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("catalog-match"))
            return GwasCatalogMatch.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("gwasrapidd"))
            return GwasRapiddCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("pics"))
            return PicsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("sparse-reml"))
            return SparseRemlCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("h2gene"))
            return H2geneCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("epixcan"))
            return EpiXcanCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("sbayess"))
            return SbayesSCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("snipar"))
            return SniparCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("genopred"))
            return GenoPredCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("cotwas"))
            return CoTwasCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("atlas-cells"))
            return AtlasCellsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("scib"))
            return ScibAtlasCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("scautoqc"))
            return ScAutoQcCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("optbinning"))
            return OptBinningCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("bayesprism"))
            return BayesPrismCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("selectsim"))
            return SelectSimCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("genes2genes"))
            return Genes2GenesCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("liana-plus"))
            return LianaPlusCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("phenograph"))
            return PhenoGraphCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("altanalyze"))
            return AltAnalyzeCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("amulet"))
            return AmuletCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("annoy"))
            return AnnoyCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("emptydropmultiome"))
            return EmptyDropMultiomeCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("ggbeeswarm"))
            return GgBeeswarmCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("tcgabiolinks"))
            return TcgaBiolinksCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("drc"))
            return DrcCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("cnmf"))
            return CnmfCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("doubletdetection"))
            return DoubletDetectionCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("scent"))
            return ScentCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("boostrfe"))
            return BoostRfeCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("rrho"))
            return RrhoCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("gwas-liftover"))
            return GwasLiftoverCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("pgrm"))
            return PgrmCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("otargen"))
            return OtargenCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("rbcor"))
            return RbcorCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("ukbtools"))
            return UkbtoolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("mapit"))
            return MapitCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("rsqlite"))
            return RsqliteCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("bretigea"))
            return BretigeaCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("atlas-neighbors"))
            return AtlasNeighborsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("nebula"))
            return NebulaCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("gut-plots"))
            return GutPlotsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("lipid-heatmap"))
            return LipidHeatmapCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("bone-enrichment"))
            return BoneEnrichmentCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("genwin"))
            return GenwinCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("rrscale"))
            return RrscaleCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("mofa"))
            return MofaCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("seriation"))
            return SeriationCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("coco-conditional"))
            return CocoConditionalCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("muon"))
            return MuonCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("snp2cell"))
            return Snp2cellCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("pumice"))
            return PumiceCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("incommon"))
            return IncommonCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("pyclone-vi"))
            return PycloneViCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("scimap"))
            return ScimapCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("cell-neighborhood"))
            return CellNeighborhoodCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("hmmcopy"))
            return HmmcopyCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("cellhint"))
            return CellHintCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("forceatlas2"))
            return ForceAtlas2Cli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("strtree"))
            return StrtreeCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("ditto-seq"))
            return DittoSeqCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("saintq"))
            return SaintqCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("protein-groups"))
            return ProteinGroupsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("variant-maps"))
            return VariantMapsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("mastr"))
            return MastrCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("snptracker"))
            return SnpTrackerCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("gwas-to-genes"))
            return GwasToGenesCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("poibm"))
            return PoibmCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("mutation-cutoff"))
            return MutationCutoffCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("graph-tables"))
            return GraphTablesCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("telseq"))
            return TelSeqCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("cellsnp"))
            return CellSnpCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("svrare"))
            return SvRareCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("sigprofiler"))
            return SigProfilerCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("ricopili"))
            return RicopiliCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("go-elite"))
            return GoEliteCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("scamp"))
            return ScampCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("pertpy"))
            return PertpyCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("speaqeasy"))
            return SpeaqeasyCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("recount"))
            return RecountCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("snapseed"))
            return SnapseedCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("spatialdata"))
            return SpatialDataCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("ieugwasr"))
            return IeugwasrCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("plinkbinr"))
            return PlinkbinrCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("cellharmony"))
            return CellHarmonyCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("giotto"))
            return GiottoCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("neuronchat"))
            return NeuronChatCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("mocha"))
            return MochaCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("multivi"))
            return MultiViCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("scimilarity"))
            return ScimilarityCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("tosica"))
            return TosicaCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("scpoli"))
            return ScPoliCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("discodivas"))
            return DiscoDivasCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("figr"))
            return FigRCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("archmap"))
            return ArchMapCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("influential"))
            return InfluentialCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("py-monocle"))
            return PyMonocleCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("pyarrow"))
            return PyArrowCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("tidyverse"))
            return TidyverseCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("shapmat"))
            return ShapmatCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("moscot"))
            return MoscotCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("microaligner"))
            return MicroAlignerCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("opencomet"))
            return OpenCometCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("diana"))
            return DianaCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("sfaira"))
            return SfairaCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("tissuetag"))
            return TissueTagCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("duonovo"))
            return DuoNovoCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("ngchm"))
            return NgchmCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("sitka"))
            return SitkaCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("adiposoft"))
            return AdiposoftCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("fish-quant"))
            return FishQuantCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("vasometrics"))
            return VasometricsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("thorin"))
            return ThorinCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("camel"))
            return CamelCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("spot-tracker"))
            return SpotTrackerCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("corneto"))
            return CornetoCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("xenium-view"))
            return XeniumViewCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("causal-fit"))
            return CausalFitCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("signals"))
            return SignalsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("postcode"))
            return PostcodeCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("snvstory"))
            return SnvstoryCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("snp-polisher"))
            return SnpPolisherCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("mucor"))
            return MucorCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("gland-roi"))
            return GlandRoiCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("gpu-atlas"))
            return GpuAtlasCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("tile-projection"))
            return TileProjectionCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("trap-histo"))
            return TrapHistoCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("micro-ct"))
            return MicroCtCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("pathway-groups"))
            return PathwayGroupsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("cancer-profiles"))
            return CancerProfilesCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("nanowell"))
            return NanowellCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("xenium-nuclei"))
            return XeniumNucleiCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("reporter-quant"))
            return ReporterQuantCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("chia-loops"))
            return ChiaLoopsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("imc-prepare"))
            return ImcPrepareCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("mesmer-masks"))
            return MesmerMasksCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("omero-review"))
            return OmeroReviewCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("gencall"))
            return GencallCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("population-diversity"))
            return PopulationDiversityCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("atlas-diagram"))
            return AtlasDiagramCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("spin-tracks"))
            return SpinTracksCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("cohort-ranks"))
            return CohortRanksCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("prs-validation"))
            return PrsValidationCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("imputed-panel"))
            return ImputedPanelCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("mutpred2-scores"))
            return Mutpred2ScoresCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("laddr"))
            return LaddrCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("metabolite-masks"))
            return MetaboliteMasksCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("protein-inference"))
            return ProteinInferenceCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("tumor-origin"))
            return TumorOriginCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("splice-evidence"))
            return SpliceEvidenceCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("heritability-partition"))
            return HeritabilityPartitionCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("cohort-burden"))
            return CohortBurdenCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("clone-tracking"))
            return CloneTrackingCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("blood-ensemble"))
            return BloodEnsembleCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("array-genotyping"))
            return ArrayGenotypingCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("direct-net"))
            return DirectNetCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("stare"))
            return StareCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("good-peaks"))
            return GoodPeaksCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("nrsa"))
            return NrsaCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("srapath"))
            return SraPathCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("saffire"))
            return SafFireCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("pretext-view"))
            return PretextViewCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("replow"))
            return RePlowCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("varscan"))
            return VarScanCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("lofreq"))
            return LoFreqCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("pisces"))
            return PiscesCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("ampliconsuite"))
            return AmpliconSuiteCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("mutect"))
            return MuTectCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("flagger"))
            return FlaggerCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("mitohpc"))
            return MitoHpcCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("mass-kde2d"))
            return MassKde2dCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("jtools"))
            return JtoolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("study-regression"))
            return StudyRegressionCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("pwr"))
            return PwrCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("parallel-dist"))
            return ParallelDistCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("gamlss"))
            return GamlssCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("psych"))
            return PsychCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("nlme"))
            return NlmeCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("bacon"))
            return BaconCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("epismoker"))
            return EpismokerCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("family-fit"))
            return FamilyFitCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("predixcan"))
            return PredixcanCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("ipa"))
            return IpaCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("pubchem"))
            return PubChemCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("genefu"))
            return GenefuCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("ic10"))
            return Ic10Cli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("omics-catalog"))
            return OmicsCatalogCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("wg-blimp"))
            return WgBlimpCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("ls-gkm"))
            return LsGkmCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("kipoi-veff2"))
            return KipoiVeffCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("enformer"))
            return EnformerCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("fusion-reports"))
            return FusionReportsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("seqpattern"))
            return SeqPatternCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("perseus"))
            return PerseusCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("model-compare"))
            return ModelCompareCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("study-plot"))
            return StudyPlotCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("flow-plots"))
            return FlowPlotsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("table-tools"))
            return TableToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("pca-project"))
            return PcaProjectCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("factorial"))
            return FactorialCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("mixed-counts"))
            return MixedCountsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("forest-model"))
            return ForestModelCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("boost-model"))
            return BoostModelCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("boruta"))
            return BorutaCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("study-stats"))
            return StudyStatsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("metafor"))
            return MetaforCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("shaprs"))
            return ShaPrsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("r2redux"))
            return ReduxCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("poolr"))
            return PoolrCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("rapidopgs"))
            return RapidoCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("smtpred"))
            return SmtCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("openmx"))
            return TwinAceCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("score-trend"))
            return ScoreTrendCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("chemstation"))
            return ChemStationCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("burden-table"))
            return BurdenTableCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("linemodels"))
            return LineModelsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("genesis-m2"))
            return GenesisM2Cli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("qqman"))
            return QqmanCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("loo"))
            return LooCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("qvalue"))
            return QvalueCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("pheatmap"))
            return PheatmapCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("complexheatmap"))
            return ComplexHeatmapCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("mast"))
            return MastCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("lme4"))
            return Lme4Cli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("opencv-image"))
            return OpenCvImageCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("ome-correction"))
            return OmeCorrectionCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("matlab-morphology"))
            return MatlabMorphologyCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("pracma"))
            return PracmaCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("roimatchpub"))
            return RoiMatchPubCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("matlab-synapses"))
            return MatlabSynapsesCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("bgenix"))
            return BgenixCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("impute5"))
            return Impute5Cli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("michigan-imputation"))
            return MichiganImputationCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("shapeit4"))
            return Shapeit4Cli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("topmed-imputation"))
            return TopmedImputationCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("bgen-writer"))
            return BgenWriterCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("peakachu"))
            return PeakachuCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("mendelian-randomization"))
            return MendelianRandomizationCli.run(Arrays.copyOfRange(arguments,1,arguments.length),output,errorOutput);
        if (arguments.length > 0 && arguments[0].equals("ggplot2"))
            return Ggplot2Cli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("temr"))
            return TemrCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("apex2r"))
            return Apex2rCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("apex-qtl"))
            return ApexQtlCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("ped-sim"))
            return PedSimCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("dorothea"))
            return DorotheaCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("snptest"))
            return SnptestCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("aracne-ap"))
            return AracneApCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("viper-activity"))
            return ViperActivityCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("germline-ibd"))
            return ClassicGermlineCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("germline2"))
            return Germline2Cli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("matchit"))
            return MatchItCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("gwas-sumstats-harmoniser"))
            return GwasHarmoniserCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("ldheatmap"))
            return LdHeatmapCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("contammix"))
            return ContamMixCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("image-studio"))
            return ImageStudioCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("angsd"))
            return AngsdCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("leehom"))
            return LeehomCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("haproh"))
            return HaprohCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("readv2"))
            return Readv2Cli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("ibdseq"))
            return IbdseqCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("ibis"))
            return IbisCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("hapne-ibd"))
            return HapNeCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("rareeffect"))
            return RareEffectCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("suppa2"))
            return SuppaCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("caviar"))
            return CaviarCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("ecaviar"))
            return EcaviarCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("finemap"))
            return FinemapCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("bcftools-study"))
            return BcfStudyCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("rmats"))
            return RmatsFitCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("easyqc"))
            return EasyQcCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("umi-tools"))
            return UmiToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("popscle"))
            return PopscleCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("vireo"))
            return VireoCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("ibd-tools"))
            return IbdWorkflowCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("loupe-tools"))
            return LoupeToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("facsdiva"))
            return FacsDivaCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("statsmodels"))
            return StatsmodelsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("numpy"))
            return NumpyCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("scipy-stats"))
            return ScipyStatsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("rphenograph"))
            return RphenographCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("sysvi"))
            return SysviCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("clumpp"))
            return ClumppCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("sprinter"))
            return SprinterCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("spyrrow"))
            return SpyrrowCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("sklearn"))
            return SklearnCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("pywgcna"))
            return PyWgcnaCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("hprep"))
            return HpRepCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("pycistarget"))
            return PyCisTargetCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("mondrian"))
            return MondrianCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("nsforest"))
            return NSForestCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("mendelvar"))
            return MendelVarCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("imcrtools"))
            return ImcRtoolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("cytomapper"))
            return CytomapperCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("destruct"))
            return DestructCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("bionano"))
            return BionanoCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("harmony-imaging"))
            return HarmonyImagingCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("bcl-convert"))
            return BclConvertCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("bcl-fastq"))
            return BclFastqCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("archr"))
            return ArchrCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("rtracklayer"))
            return RtracklayerCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("interproscan"))
            return InterproscanCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("verkko"))
            return VerkkoCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("syri"))
            return SyriCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("jalview"))
            return JalviewCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("arriba-call"))
            return ArribaCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("arriba-vcf"))
            return ArribaVcfCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("stereopy-seurat"))
            return StereopySeuratCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && (arguments[0].equals("stereopy-convert") || arguments[0].equals("stereopy-bin-gem")))
            return StereopyCli.run(arguments[0], Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("gsmap-cauchy"))
            return GsMapCauchyCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("commot"))
            return CommotCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("commot-direction"))
            return CommotDirectionCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("predictdb"))
            return PredictDbCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("chimerax"))
            return ChimeraXCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("majiq-cat"))
            return MajiqCatCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("majiq"))
            return MajiqCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("locityper"))
            return LocityperCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("ilastik"))
            return IlastikCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("bin2cell"))
            return Bin2CellCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("stardist"))
            return StarDistCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("bayesspace"))
            return BayesSpaceCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("visium-matrix"))
            return VisiumMatrixCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("softimpute"))
            return SoftImputeCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("autocomplete"))
            return AutoCompleteCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("haploreg"))
            return HaploRegToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("alignment-tools"))
            return AlignmentToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("hts-tools"))
            return HtsToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("read-align"))
            return ReadAlignmentCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("gatk-tools"))
            return GatkToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("star-tools"))
            return StarToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("starsolo-tools"))
            return StarSoloToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("bwa-mem2-tools"))
            return BwaMem2ToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("hicpro-tools"))
            return HicProToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("juicer-tools"))
            return JuicerToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("celltypist-tools"))
            return CellTypistToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("milo-tools"))
            return MiloToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("slingshot-tools"))
            return SlingshotToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("mungesumstats-tools"))
            return MungeSumstatsToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("scdblfinder-tools"))
            return ScDblFinderToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("mutect2-tools"))
            return Mutect2ToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("strelka2-tools"))
            return Strelka2ToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("gentrain"))
            return GentrainCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("artms"))
            return ArtmsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("pmdtools"))
            return PmdtoolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("shortread"))
            return ShortreadCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("cellrank"))
            return CellrankCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("multcomp"))
            return MultcompCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("vcftools"))
            return VcftoolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("r-survival"))
            return RSurvivalCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("matplotlib"))
            return MatplotlibCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("pegasus"))
            return PegasusCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("anndata"))
            return AnnDataCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("glnexus"))
            return GlnexusCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("grnboost2"))
            return GrnBoost2Cli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("gwama-native"))
            return GwamaNative.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("gwama-sex"))
            return GwamaSex.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("r-stats"))
            return RStatsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("geneoverlap"))
            return GeneOverlapCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("drug2cell"))
            return Drug2CellCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("harmony-pytorch"))
            return HarmonyPytorchCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("scib-metrics"))
            return ScibMetricsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("milopy"))
            return MilopyCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("bbknn"))
            return BbknnCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("decoupler"))
            return DecouplerCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("nucfreq"))
            return NucfreqCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("steinbock"))
            return SteinbockCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("ccplotr"))
            return CcplotrCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("ggdist"))
            return GgdistCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("isafe"))
            return IsafeCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("zcall"))
            return ZcallCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("bismark-tools"))
            return BismarkToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("yap168-tools"))
            return Yap168ToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("whatshap-tools"))
            return WhatsHapToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("glimpse-tools"))
            return GlimpseToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("scran-tools"))
            return ScranToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("genomic-signal"))
            return GenomicSignalCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("track-peaks"))
            return TrackPeakCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("regenie-tools"))
            return RegenieToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("coordinate-lift"))
            return CoordinateLiftCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("feature-counts"))
            return FeatureCountsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("minimap-tools"))
            return MinimapToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("hisat-tools"))
            return HisatToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("trimmomatic-tools"))
            return TrimmomaticToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("enrichment-tools"))
            return EnrichmentToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("favor-annotate"))
            return FavorAnnotatorCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("fuma-tools"))
            return FumaToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("trim-galore-reads"))
            return TrimGaloreReadsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("flash-reads"))
            return FlashReadsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("motif-scan"))
            return MotifScanCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("fimo-tools"))
            return FimoToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("genotype-score"))
            return GenotypeScoreCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("beagle-tools"))
            return BeagleToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("prs-cs-tools"))
            return PrsCsToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("molecular-geometry"))
            return MolecularGeometryCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("electrostatic-grid"))
            return ElectrostaticGridCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("apbs-tools"))
            return ApbsToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("igv-tools"))
            return IgvToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("unrelated-select"))
            return UnrelatedSelectCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("saige-tools"))
            return SaigeToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("saige-gene-tools"))
            return SaigeGeneToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("admixture-tools"))
            return AdmixtureToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("eagle-tools"))
            return EagleToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("shapeit-tools"))
            return ShapeitToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("pal2nal-tools"))
            return Pal2NalToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("mashr-tools"))
            return MashToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("fastp-tools"))
            return FastpToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("ldstore-tools"))
            return LdstoreToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("mafft-tools"))
            return MafftToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("iqtree-tools"))
            return IqtreeToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("repeat-tools"))
            return RepeatToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("idep"))
            return IdepCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("minimac-tools"))
            return MinimacToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("homer-scan"))
            return HomerScanCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("homer-tools"))
            return HomerToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("pdb2pqr-tools"))
            return Pdb2pqrToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("potential-surface"))
            return PymolPotentialCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("pymol-tools"))
            return PymolToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("plink-tools"))
            return PlinkToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("trim-galore-tools"))
            return TrimGaloreToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("kallisto-tools"))
            return KallistoToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("transcript-import"))
            return TranscriptImportCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("quantile-normalize"))
            return QuantileNormalizeCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("deep-tools"))
            return DeepToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("diamond-tools"))
            return DiamondToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("scdrs-tools"))
            return ScdrsToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("mtag-tools"))
            return MtagToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("genesis-tools"))
            return GenesisWorkflowToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("snprelate-tools"))
            return SnprelateToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("cellchat-tools"))
            return CellChatToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("cistarget-tools"))
            return CisTargetWorkflowCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("mrmega-tools"))
            return MrMegaWorkflowCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("magma-tools"))
            return MagmaToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("single-cell-qc"))
            return SingleCellQcCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("cellbender-tools"))
            return CellBenderToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("plot"))
            try {
                return PlotCli.run(Arrays.copyOfRange(
                    arguments, 1, arguments.length), output, errorOutput);
            } catch (IOException exception) {
                throw new IllegalArgumentException(exception.getMessage(), exception);
            }
        if(arguments.length>0 && arguments[0].equals("single-cell"))
            return SingleCellCli.run(Arrays.copyOfRange(arguments,1,arguments.length),output,errorOutput);
        if(arguments.length>0 && arguments[0].equals("spatial"))
            return SpatialCli.run(Arrays.copyOfRange(arguments,1,arguments.length),output,errorOutput);
        if(arguments.length>0 && arguments[0].equals("variant-tools"))
            return VariantToolsCli.run(Arrays.copyOfRange(arguments,1,arguments.length),output,errorOutput);
        if(arguments.length>0 && java.util.Set.of("variant-db","variant-annotate","variant-consequence","variant-score").contains(arguments[0]))
            return VariantFollowupCli.run(arguments[0],Arrays.copyOfRange(arguments,1,arguments.length),output,errorOutput);
        if(arguments.length>0 && arguments[0].equals("network"))
            return NetworkCli.run(Arrays.copyOfRange(arguments,1,arguments.length),output,errorOutput);
        if (arguments.length > 0 && java.util.Set.of("censored-regression", "ordinal-regression",
                "rare-events-logit", "survey-regression").contains(arguments[0]))
            return InferenceCli.run(arguments[0], Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (Arrays.asList(arguments).contains("--enrichment"))
            return EnrichmentCli.run(arguments, output, errorOutput);
        if (arguments.length > 0 && java.util.Set.of("ldsc", "twas", "pwas", "genomic-factor").contains(arguments[0]))
            return SummaryXwasCli.run(arguments[0], Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && java.util.Set.of("score-train", "score-apply").contains(arguments[0]))
            return ScoreCli.run(arguments[0], Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("grm"))
            return GrmCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("rare-score"))
            return RareScoreCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("rare-meta"))
            return RareMetaCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("conditional-score"))
            return ConditionalScoreCli.run(Arrays.copyOfRange(
                arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && (arguments[0].equals("confounders")
                || arguments[0].equals("batch-adjust")))
            return ConfounderCli.run(arguments[0], Arrays.copyOfRange(
                arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && java.util.Set.of("differential",
                "ewas-regions", "multiple-test", "multiple-impute", "mi-pool")
                .contains(arguments[0]))
            return XwasInferenceCli.run(arguments[0], Arrays.copyOfRange(
                arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("glm-predict"))
            return PredictionCli.run(Arrays.copyOfRange(
                arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("iv-regression"))
            return InstrumentalVariableCli.run(Arrays.copyOfRange(
                arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("arima-regression"))
            return ArimaRegressionCli.run(Arrays.copyOfRange(
                arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && (arguments[0].equals("meta-analysis")
                || arguments[0].equals("meta-regression")))
            return MetaCli.run(arguments[0], Arrays.copyOfRange(
                arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("ld-db"))
            return LdDatabaseCli.run(Arrays.copyOfRange(
                arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("mr-linked"))
            return LinkedMrCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("mr-instruments"))
            return MrInstrumentCli.run(Arrays.copyOfRange(
                arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("clump"))
            return LdClumpCli.run(Arrays.copyOfRange(
                arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("mr-xwas"))
            return MrXwasCli.run(Arrays.copyOfRange(
                arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("mr-estimate"))
            return MrEstimatorCli.run(Arrays.copyOfRange(
                arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("mr-mvmr"))
            return MultivariableMrCli.run(Arrays.copyOfRange(
                arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("mr-multivariate"))
            return MultivariateMrCli.run(Arrays.copyOfRange(
                arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("coloc-clpp"))
            return CredibleSetClppCli.run(Arrays.copyOfRange(
                arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("pangenie"))
            return PanGenieCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("chip-motifs"))
            return ChipMotifsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("mouse-mapping"))
            return MouseMappingCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("duplexpipe"))
            return DuplexPipeCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("celloracle"))
            return CellOracleCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("sylph"))
            return SylphCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("flye"))
            return FlyeCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("pilon"))
            return PilonCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("centrimo"))
            return CentrimoCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("gtdbtk"))
            return GtdbTkCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("winnowmap"))
            return WinnowmapOriginal.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("maxlfq"))
            return MaxLfqCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("polysolver"))
            return PolysolverCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("hla-copy"))
            return HlaCopyCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("sequenza"))
            return SequenzaCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("p042-somatic-qc"))
            return P042SomaticQcCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("exome-tmb"))
            return ExomeTmbCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("abi-sds"))
            return AbiSdsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("isabl"))
            return IsablCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("art-illumina"))
            return ArtIlluminaCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("immuannot"))
            return ImmuannotCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("t1k"))
            return T1kCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("jellyfish"))
            return JellyfishCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("vt-prepare"))
            return VtPrepareCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("rtg-merge"))
            return RtgMergeCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("rtg-eval"))
            return RtgEvalCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("dipcall"))
            return DipcallCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("sb-task"))
            return SevenBridgesTaskCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("seven-bridges-qc"))
            return SevenBridgesQcCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("medaka"))
            return MedakaModel.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("rerio"))
            return RerioModel.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("dorado"))
            return DoradoCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("ccs"))
            return PacBioCcsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("gvcf-sexcheck"))
            return GvcfSexCheckCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("bambi"))
            return BambiCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("read-haps"))
            return ReadHapsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("bamqc"))
            return BamQcCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("svimmer"))
            return SvimmerCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("ukb-array-index"))
            return UkbArrayIndexCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("ukb-loci"))
            return UkbLociCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("pandas-tables"))
            return PandasTablesCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("pge-dlpfc"))
            return PgeDlpfcCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("heca-fgwas"))
            return HecaFgwasCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("plink-clump"))
            return PlinkClumpCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("plink-meta"))
            return PlinkMetaCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("seurat-module"))
            return SeuratModuleCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("seurat-groups"))
            return SeuratGroupsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("ukb-collapse-meta"))
            return UkbCollapseMetaCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("singlem"))
            return SinglemCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("binchicken"))
            return BinchickenCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("coverm"))
            return CovermCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("checkm2"))
            return Checkm2Cli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("archaeal-rna"))
            return ArchaealRnaCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("chip-zwart"))
            return ChipZwartCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("hyphy"))
            return HyPhyCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("ete3"))
            return Ete3Cli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("clapanalysis"))
            return ClapAnalysisCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("splitpipe"))
            return SplitPipeCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("bd-rhapsody"))
            return BdRhapsodyCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("human-psm"))
            return HumanPsmCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("fusionmap"))
            return FusionMapCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("mapsplice"))
            return MapSpliceCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("fusioncatcher"))
            return FusionCatcherCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("cicero-fusion"))
            return CiceroFusionCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("human-fragments"))
            return HumanFragmentsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("human-precursors"))
            return HumanPrecursorsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("maxquant-tmt"))
            return MaxQuantTmtCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("lush-dnaseq"))
            return LushCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("shimao"))
            return ShimaoCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("seqinr"))
            return SeqinrCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("svim-asm"))
            return SvimAsmCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("flexidot"))
            return FlexiDotCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("crop-sv"))
            return CropSvCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("mummer"))
            return MummerCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("survivor"))
            return SurvivorCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("pbsv"))
            return PbsvCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("longread-qc"))
            return LongReadQcCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("atlas-fastq"))
            return AtlasFastqCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("jaffa"))
            return JaffaCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("stainedglass"))
            return StainedGlassCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("pretext-map"))
            return PretextMapCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("alistat"))
            return AlistatCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("nanofilt"))
            return NanoFiltCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("rustybam"))
            return RustybamCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("samblaster"))
            return SamblasterCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("modcalls"))
            return ModcallsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("coloc-signals"))
            return ColocSignalsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("coloc-abf"))
            return ColocAbfWorkflowCli.run(Arrays.copyOfRange(
                arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && (arguments[0].equals("susie")
                || arguments[0].equals("coloc")))
            return FineMappingCli.run(arguments[0], Arrays.copyOfRange(
                arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && arguments[0].equals("mediation"))
            return MediationCli.run(Arrays.copyOfRange(
                arguments, 1, arguments.length), output, errorOutput);
        if (arguments.length > 0 && (arguments[0].equals("beta-regression")
                || arguments[0].equals("penalized-regression")))
            return RegressionCli.run(arguments[0], Arrays.copyOfRange(
                arguments, 1, arguments.length), output, errorOutput);
        CliOptions options;
        try {
            options = CliOptions.parse(arguments);
            if (options.help) {
                output.println(help());
                return 0;
            }
            if (options.version) {
                output.println(version());
                return 0;
            }
            options.validateForRun();
        } catch (RuntimeException exception) {
            errorOutput.println("jlinalg: " + exception.getMessage());
            errorOutput.println("Use --help for usage.");
            return 2;
        }

        RunLog log = null;
        try {
            if (!options.noLog)
                log = RunLog.open(options.logPath(), options.resume);
            info(log, "version=" + version());
            info(log, "command=" + String.join(" ", arguments));
            info(log, "java=" + System.getProperty("java.version"));
            info(log, "max_heap_bytes=" + Runtime.getRuntime().maxMemory());
            FormulaPlan plan = FormulaPlan.parse(options.formula);
            if (plan.hasOmics() && options.omics == null)
                throw new IllegalArgumentException(
                    "formula contains <omics> but --omics is absent");
            if (!plan.hasOmics() && options.omics != null)
                throw new IllegalArgumentException(
                    "--omics requires a <omics> formula term");
            AnalysisRunner runner = new AnalysisRunner(
                options, plan, log, output);
            int result = runner.execute();
            complete(log, "complete");
            return result;
        } catch (Exception exception) {
            try {
                error(log, exception.getClass().getSimpleName()
                    + ": " + exception.getMessage());
                complete(log, "failed");
            } catch (IOException ignored) {
                // Preserve the original failure.
            }
            errorOutput.println("jlinalg: " + exception.getMessage());
            if (log == null) exception.printStackTrace(errorOutput);
            return 1;
        } finally {
            if (log != null) {
                try {
                    log.close();
                } catch (IOException exception) {
                    errorOutput.println(
                        "jlinalg: failed to close log: " + exception.getMessage());
                }
            }
        }
    }

    static String version() {
        String value = JLinAlgCli.class.getPackage()
            .getImplementationVersion();
        return value == null ? "development" : value;
    }

    private static void info(RunLog log, String message) throws IOException {
        if (log != null) log.info(message);
    }
    private static void error(RunLog log, String message) throws IOException {
        if (log != null) log.error(message);
    }
    private static void complete(RunLog log, String status) throws IOException {
        if (log != null) log.complete(status);
    }

    private static String help() {
        return """
            Usage:
              java -jar omicsmatic-<version>.jar slingshot-tools --help
              java -jar omicsmatic-<version>.jar mungesumstats-tools --help
              java -jar omicsmatic-<version>.jar scdblfinder-tools --help
              java -jar omicsmatic-<version>.jar mutect2-tools --help
              java -jar omicsmatic-<version>.jar strelka2-tools --help
              java -jar omicsmatic-<version>.jar gentrain --help
              java -jar omicsmatic-<version>.jar zcall --help
              java -jar omicsmatic-<version>.jar isafe --help
              java -jar omicsmatic-<version>.jar artms --help
              java -jar omicsmatic-<version>.jar pmdtools --help
              java -jar omicsmatic-<version>.jar shortread --help
              java -jar omicsmatic-<version>.jar pegasus --help
              java -jar omicsmatic-<version>.jar vcftools --help
              java -jar omicsmatic-<version>.jar r-survival --help
              java -jar omicsmatic-<version>.jar multcomp --help
              java -jar omicsmatic-<version>.jar matplotlib --help
              java -jar omicsmatic-<version>.jar cellrank --help
              java -jar omicsmatic-<version>.jar anndata --help
              java -jar omicsmatic-<version>.jar glnexus --help
              java -jar omicsmatic-<version>.jar grnboost2 --help
              java -jar omicsmatic-<version>.jar gwama-native --help
              java -jar omicsmatic-<version>.jar gwama-sex --help
              java -jar omicsmatic-<version>.jar r-stats --help
              java -jar omicsmatic-<version>.jar geneoverlap --help
              java -jar omicsmatic-<version>.jar drug2cell --help
              java -jar omicsmatic-<version>.jar harmony-pytorch --help
              java -jar omicsmatic-<version>.jar scib-metrics --help
              java -jar omicsmatic-<version>.jar milopy --help
              java -jar omicsmatic-<version>.jar bbknn --help
              java -jar omicsmatic-<version>.jar decoupler --help
              java -jar omicsmatic-<version>.jar nucfreq --help
              java -jar omicsmatic-<version>.jar steinbock --help
              java -jar omicsmatic-<version>.jar ccplotr --help
              java -jar omicsmatic-<version>.jar ggdist --help
              java -jar omicsmatic-<version>.jar bismark-tools --help
              java -jar omicsmatic-<version>.jar yap168-tools --help
              java -jar omicsmatic-<version>.jar whatshap-tools --help
              java -jar omicsmatic-<version>.jar glimpse-tools --help
              java -jar omicsmatic-<version>.jar scran-tools --help
              java -jar omicsmatic-<version>.jar plot --help
              java -jar omicsmatic-<version>.jar study --help
              java -jar omicsmatic-<version>.jar signature-score --help
              java -jar omicsmatic-<version>.jar tangram --help
              java -jar omicsmatic-<version>.jar rctd --help
              java -jar omicsmatic-<version>.jar infercnv --help
              java -jar omicsmatic-<version>.jar gsva-score --help
              java -jar omicsmatic-<version>.jar intervals --help
              java -jar omicsmatic-<version>.jar scvi-tools --help
              java -jar omicsmatic-<version>.jar scarches-transfer --help
              java -jar omicsmatic-<version>.jar column-normality --help
              java -jar omicsmatic-<version>.jar rsem-tools --help
              java -jar omicsmatic-<version>.jar cell-embed --help
              java -jar omicsmatic-<version>.jar ewce --help
              java -jar omicsmatic-<version>.jar mixer --help
              java -jar omicsmatic-<version>.jar dexseq --help
              java -jar omicsmatic-<version>.jar eqtl-enrichment --help
              java -jar omicsmatic-<version>.jar allelic-series --help
              java -jar omicsmatic-<version>.jar ashr --help
              java -jar omicsmatic-<version>.jar gsa-mixer --help
              java -jar omicsmatic-<version>.jar magma-celltyping --help
              java -jar omicsmatic-<version>.jar bridgeprs --help
              java -jar omicsmatic-<version>.jar meta-saige --help
              java -jar omicsmatic-<version>.jar megahit --help
              java -jar omicsmatic-<version>.jar metabat2 --help
              java -jar omicsmatic-<version>.jar drep --help
              java -jar omicsmatic-<version>.jar sequence-qc --help
              java -jar omicsmatic-<version>.jar sequence-tools --help
              java -jar omicsmatic-<version>.jar alignment-tools --help
              java -jar omicsmatic-<version>.jar visium-matrix --help
              java -jar omicsmatic-<version>.jar bayesspace --help
              java -jar omicsmatic-<version>.jar ilastik --help
              java -jar omicsmatic-<version>.jar locityper --help
              java -jar omicsmatic-<version>.jar majiq --help
              java -jar omicsmatic-<version>.jar majiq-cat --help
              java -jar omicsmatic-<version>.jar stereopy-convert --help
              java -jar omicsmatic-<version>.jar arriba-call --help
              java -jar omicsmatic-<version>.jar arriba-vcf --help
              java -jar omicsmatic-<version>.jar stereopy-bin-gem --help
              java -jar omicsmatic-<version>.jar stereopy-seurat --help
              java -jar omicsmatic-<version>.jar gsmap-cauchy --help
              java -jar omicsmatic-<version>.jar commot --help
              java -jar omicsmatic-<version>.jar commot-direction --help
              java -jar omicsmatic-<version>.jar predictdb --help
              java -jar omicsmatic-<version>.jar chimerax --help
              java -jar omicsmatic-<version>.jar jalview --help
                java -jar omicsmatic-<version>.jar interproscan --help
                java -jar omicsmatic-<version>.jar rtracklayer --help
                java -jar omicsmatic-<version>.jar archr --help
                java -jar omicsmatic-<version>.jar bcl-fastq --help
                java -jar omicsmatic-<version>.jar destruct --help
                java -jar omicsmatic-<version>.jar statsmodels --help
                java -jar omicsmatic-<version>.jar numpy --help
                java -jar omicsmatic-<version>.jar scipy-stats --help
                java -jar omicsmatic-<version>.jar rphenograph --help
                java -jar omicsmatic-<version>.jar sysvi --help
                java -jar omicsmatic-<version>.jar clumpp --help
                java -jar omicsmatic-<version>.jar sprinter --help
                java -jar omicsmatic-<version>.jar spyrrow communication --help
                java -jar omicsmatic-<version>.jar sklearn pca --help
                java -jar omicsmatic-<version>.jar sklearn tsne --help
                java -jar omicsmatic-<version>.jar sklearn pls --help
                java -jar omicsmatic-<version>.jar pywgcna --help
                java -jar omicsmatic-<version>.jar hprep --help
                java -jar omicsmatic-<version>.jar pycistarget --help
                java -jar omicsmatic-<version>.jar mondrian --help
                java -jar omicsmatic-<version>.jar nsforest --help
                java -jar omicsmatic-<version>.jar mendelvar --help
                java -jar omicsmatic-<version>.jar imcrtools --help
                java -jar omicsmatic-<version>.jar cytomapper --help
                java -jar omicsmatic-<version>.jar bionano --help
                java -jar omicsmatic-<version>.jar harmony-imaging --help
                java -jar omicsmatic-<version>.jar bcl-convert --help
                java -jar omicsmatic-<version>.jar facsdiva --help
                java -jar omicsmatic-<version>.jar loupe-tools --help
                java -jar omicsmatic-<version>.jar bcftools-study --help
                java -jar omicsmatic-<version>.jar rmats --help
                java -jar omicsmatic-<version>.jar easyqc --help
                java -jar omicsmatic-<version>.jar umi-tools --help
                java -jar omicsmatic-<version>.jar popscle --help
                java -jar omicsmatic-<version>.jar vireo --help
                java -jar omicsmatic-<version>.jar ibd-tools --help
              java -jar omicsmatic-<version>.jar verkko --help
              java -jar omicsmatic-<version>.jar syri --help
              java -jar omicsmatic-<version>.jar stardist --help
              java -jar omicsmatic-<version>.jar lava --help
              java -jar omicsmatic-<version>.jar bayesdel --help
              java -jar omicsmatic-<version>.jar vest4 --help
              java -jar omicsmatic-<version>.jar delly --help
              java -jar omicsmatic-<version>.jar manta --help
              java -jar omicsmatic-<version>.jar expansionhunter --help
              java -jar omicsmatic-<version>.jar expansionhunter-denovo --help
              java -jar omicsmatic-<version>.jar re2c --help
              java -jar omicsmatic-<version>.jar reviewer --help
              java -jar omicsmatic-<version>.jar numbat --help
              java -jar omicsmatic-<version>.jar ciri --help
              java -jar omicsmatic-<version>.jar star-fusion --help
              java -jar omicsmatic-<version>.jar isoquant --help
              java -jar omicsmatic-<version>.jar ribowaltz --help
              java -jar omicsmatic-<version>.jar nichenet --help
              java -jar omicsmatic-<version>.jar lcv --help
              java -jar omicsmatic-<version>.jar tissue --help
              java -jar omicsmatic-<version>.jar spage --help
              java -jar omicsmatic-<version>.jar popv --help
              java -jar omicsmatic-<version>.jar sccomp --help
              java -jar omicsmatic-<version>.jar metilene --help
              java -jar omicsmatic-<version>.jar methyldackel --help
              java -jar omicsmatic-<version>.jar seaborn --help
              java -jar omicsmatic-<version>.jar bwa-meth --help
              java -jar omicsmatic-<version>.jar gwas-sumstats-harmoniser --help
              java -jar omicsmatic-<version>.jar ltpi --help
              java -jar omicsmatic-<version>.jar moscovery --help
              java -jar omicsmatic-<version>.jar majiqtl --help
              java -jar omicsmatic-<version>.jar liftover-r --help
              java -jar omicsmatic-<version>.jar magic --help
              java -jar omicsmatic-<version>.jar scdist --help
              java -jar omicsmatic-<version>.jar dragen --help
              java -jar omicsmatic-<version>.jar fragpipe --help
              java -jar omicsmatic-<version>.jar saintexpress --help
              java -jar omicsmatic-<version>.jar rann --help
              java -jar omicsmatic-<version>.jar ballgown --help
              java -jar omicsmatic-<version>.jar annotationhub --help
              java -jar omicsmatic-<version>.jar biocgenerics --help
              java -jar omicsmatic-<version>.jar biocfilecache --help
              java -jar omicsmatic-<version>.jar kernelshap --help
              java -jar omicsmatic-<version>.jar fame --help
              java -jar omicsmatic-<version>.jar sme --help
              java -jar omicsmatic-<version>.jar mvmapit --help
              java -jar omicsmatic-<version>.jar bigwig-merge --help
              java -jar omicsmatic-<version>.jar bamscale --help
              java -jar omicsmatic-<version>.jar macs3 --help
              java -jar omicsmatic-<version>.jar biobambam2 --help
              java -jar omicsmatic-<version>.jar dupradar --help
              java -jar omicsmatic-<version>.jar bowtie1 --help
              java -jar omicsmatic-<version>.jar ataqv --help
              java -jar omicsmatic-<version>.jar fit-hichip --help
              java -jar omicsmatic-<version>.jar imaris --help
              java -jar omicsmatic-<version>.jar matlab --help
              java -jar omicsmatic-<version>.jar cbioportal --help
              java -jar omicsmatic-<version>.jar ldlink --help
              java -jar omicsmatic-<version>.jar ldlinkr --help
              java -jar omicsmatic-<version>.jar macs2 --help
              java -jar omicsmatic-<version>.jar genomestudio --help
              java -jar omicsmatic-<version>.jar glmnet --help
              java -jar omicsmatic-<version>.jar logistf --help
              java -jar omicsmatic-<version>.jar hyprcoloc --help
              java -jar omicsmatic-<version>.jar locuszoom --help
              java -jar omicsmatic-<version>.jar ukbnmr --help
              java -jar omicsmatic-<version>.jar ampliconclassifier --help
              java -jar omicsmatic-<version>.jar cellpose --help
              java -jar omicsmatic-<version>.jar freebayes --help
              java -jar omicsmatic-<version>.jar genabel --help
              java -jar omicsmatic-<version>.jar haploview --help
              java -jar omicsmatic-<version>.jar david --help
              java -jar omicsmatic-<version>.jar oncokb --help
              java -jar omicsmatic-<version>.jar phm --help
              java -jar omicsmatic-<version>.jar peacok --help
              java -jar omicsmatic-<version>.jar ccgwas --help
              java -jar omicsmatic-<version>.jar emmax --help
              java -jar omicsmatic-<version>.jar iranges --help
              java -jar omicsmatic-<version>.jar verifybamid --help
              java -jar omicsmatic-<version>.jar verifybamid2 --help
              java -jar omicsmatic-<version>.jar growth-models --help
              java -jar omicsmatic-<version>.jar robust-eqtl --help
              java -jar omicsmatic-<version>.jar rmpfr --help
              java -jar omicsmatic-<version>.jar deepvariant --help
              java -jar omicsmatic-<version>.jar macsiqview --help
              java -jar omicsmatic-<version>.jar msmc --help
              java -jar omicsmatic-<version>.jar poplddecay --help
              java -jar omicsmatic-<version>.jar demultiplex2 --help
              java -jar omicsmatic-<version>.jar dropest --help
              java -jar omicsmatic-<version>.jar gaston --help
              java -jar omicsmatic-<version>.jar genorm --help
              java -jar omicsmatic-<version>.jar geomxtools --help
              java -jar omicsmatic-<version>.jar gepia2 --help
              java -jar omicsmatic-<version>.jar hapcon --help
              java -jar omicsmatic-<version>.jar hapgen2 --help
              java -jar omicsmatic-<version>.jar lcmlkin --help
              java -jar omicsmatic-<version>.jar ldblockshow --help
              java -jar omicsmatic-<version>.jar metasoft --help
              java -jar omicsmatic-<version>.jar msprime --help
              java -jar omicsmatic-<version>.jar oncoscore --help
              java -jar omicsmatic-<version>.jar pesca --help
              java -jar omicsmatic-<version>.jar scater --help
              java -jar omicsmatic-<version>.jar scikit-allel --help
              java -jar omicsmatic-<version>.jar semopy --help
              java -jar omicsmatic-<version>.jar xena --help
              java -jar omicsmatic-<version>.jar vcffilter --help
              java -jar omicsmatic-<version>.jar vistoseg --help
              java -jar omicsmatic-<version>.jar macs-iq-view --help
              java -jar omicsmatic-<version>.jar pascal --help
              java -jar omicsmatic-<version>.jar gpu-coloc --help
              java -jar omicsmatic-<version>.jar mr-link-2 --help
              java -jar omicsmatic-<version>.jar mrlocus --help
              java -jar omicsmatic-<version>.jar megaprs --help
              java -jar omicsmatic-<version>.jar hornet --help
              java -jar omicsmatic-<version>.jar xpclr --help
              java -jar omicsmatic-<version>.jar ape --help
              java -jar omicsmatic-<version>.jar bedops --help
              java -jar omicsmatic-<version>.jar phylip --help
              java -jar omicsmatic-<version>.jar psmc --help
              java -jar omicsmatic-<version>.jar selscan --help
              java -jar omicsmatic-<version>.jar tassel --help
              java -jar omicsmatic-<version>.jar treemix --help
              java -jar omicsmatic-<version>.jar tskibd --help
              java -jar omicsmatic-<version>.jar hornet-remap --help
              java -jar omicsmatic-<version>.jar brainxcan --help
              java -jar omicsmatic-<version>.jar plsrglm --help
              java -jar omicsmatic-<version>.jar prsmix --help
              java -jar omicsmatic-<version>.jar gem-gwas --help
              java -jar omicsmatic-<version>.jar consensusclusterplus --help
              java -jar omicsmatic-<version>.jar qctool --help
              java -jar omicsmatic-<version>.jar term-network --help
              java -jar omicsmatic-<version>.jar missense-votes --help
              java -jar omicsmatic-<version>.jar revel --help
              java -jar omicsmatic-<version>.jar refgene --help
              java -jar omicsmatic-<version>.jar italk --help
              java -jar omicsmatic-<version>.jar catalog-match --help
              java -jar omicsmatic-<version>.jar gwasrapidd --help
              java -jar omicsmatic-<version>.jar pics --help
              java -jar omicsmatic-<version>.jar sparse-reml --help
              java -jar omicsmatic-<version>.jar h2gene --help
              java -jar omicsmatic-<version>.jar epixcan --help
              java -jar omicsmatic-<version>.jar sbayess --help
              java -jar omicsmatic-<version>.jar snipar --help
              java -jar omicsmatic-<version>.jar genopred --help
              java -jar omicsmatic-<version>.jar cotwas --help
              java -jar omicsmatic-<version>.jar atlas-cells --help
              java -jar omicsmatic-<version>.jar scib --help
              java -jar omicsmatic-<version>.jar scautoqc --help
              java -jar omicsmatic-<version>.jar optbinning --help
              java -jar omicsmatic-<version>.jar bayesprism --help
              java -jar omicsmatic-<version>.jar selectsim --help
              java -jar omicsmatic-<version>.jar genes2genes --help
              java -jar omicsmatic-<version>.jar liana-plus --help
              java -jar omicsmatic-<version>.jar phenograph --help
              java -jar omicsmatic-<version>.jar altanalyze --help
              java -jar omicsmatic-<version>.jar amulet --help
              java -jar omicsmatic-<version>.jar annoy --help
              java -jar omicsmatic-<version>.jar emptydropmultiome --help
              java -jar omicsmatic-<version>.jar ggbeeswarm --help
              java -jar omicsmatic-<version>.jar tcgabiolinks --help
              java -jar omicsmatic-<version>.jar drc --help
              java -jar omicsmatic-<version>.jar cnmf --help
              java -jar omicsmatic-<version>.jar doubletdetection --help
              java -jar omicsmatic-<version>.jar scent --help
              java -jar omicsmatic-<version>.jar boostrfe --help
              java -jar omicsmatic-<version>.jar rrho --help
              java -jar omicsmatic-<version>.jar gwas-liftover --help
              java -jar omicsmatic-<version>.jar pgrm --help
              java -jar omicsmatic-<version>.jar otargen --help
              java -jar omicsmatic-<version>.jar rbcor --help
              java -jar omicsmatic-<version>.jar ukbtools --help
              java -jar omicsmatic-<version>.jar mapit --help
              java -jar omicsmatic-<version>.jar rsqlite --help
              java -jar omicsmatic-<version>.jar bretigea --help
              java -jar omicsmatic-<version>.jar atlas-neighbors --help
              java -jar omicsmatic-<version>.jar nebula --help
              java -jar omicsmatic-<version>.jar gut-plots --help
              java -jar omicsmatic-<version>.jar lipid-heatmap --help
              java -jar omicsmatic-<version>.jar bone-enrichment --help
              java -jar omicsmatic-<version>.jar genwin --help
              java -jar omicsmatic-<version>.jar rrscale --help
              java -jar omicsmatic-<version>.jar mofa --help
              java -jar omicsmatic-<version>.jar seriation --help
              java -jar omicsmatic-<version>.jar coco-conditional --help
              java -jar omicsmatic-<version>.jar muon --help
              java -jar omicsmatic-<version>.jar snp2cell --help
              java -jar omicsmatic-<version>.jar pumice --help
              java -jar omicsmatic-<version>.jar incommon --help
              java -jar omicsmatic-<version>.jar pyclone-vi --help
              java -jar omicsmatic-<version>.jar scimap --help
              java -jar omicsmatic-<version>.jar cell-neighborhood --help
              java -jar omicsmatic-<version>.jar hmmcopy --help
              java -jar omicsmatic-<version>.jar cellhint --help
              java -jar omicsmatic-<version>.jar forceatlas2 --help
              java -jar omicsmatic-<version>.jar strtree --help
              java -jar omicsmatic-<version>.jar ditto-seq --help
              java -jar omicsmatic-<version>.jar saintq --help
              java -jar omicsmatic-<version>.jar protein-groups --help
              java -jar omicsmatic-<version>.jar variant-maps --help
              java -jar omicsmatic-<version>.jar mastr --help
              java -jar omicsmatic-<version>.jar snptracker --help
              java -jar omicsmatic-<version>.jar gwas-to-genes --help
              java -jar omicsmatic-<version>.jar poibm --help
              java -jar omicsmatic-<version>.jar mutation-cutoff --help
              java -jar omicsmatic-<version>.jar graph-tables --help
              java -jar omicsmatic-<version>.jar telseq --help
              java -jar omicsmatic-<version>.jar cellsnp --help
              java -jar omicsmatic-<version>.jar svrare --help
              java -jar omicsmatic-<version>.jar sigprofiler --help
              java -jar omicsmatic-<version>.jar ricopili --help
              java -jar omicsmatic-<version>.jar go-elite --help
              java -jar omicsmatic-<version>.jar scamp --help
              java -jar omicsmatic-<version>.jar pertpy --help
              java -jar omicsmatic-<version>.jar speaqeasy --help
              java -jar omicsmatic-<version>.jar recount --help
              java -jar omicsmatic-<version>.jar snapseed --help
              java -jar omicsmatic-<version>.jar spatialdata --help
              java -jar omicsmatic-<version>.jar ieugwasr --help
              java -jar omicsmatic-<version>.jar plinkbinr --help
              java -jar omicsmatic-<version>.jar cellharmony --help
              java -jar omicsmatic-<version>.jar giotto --help
              java -jar omicsmatic-<version>.jar neuronchat --help
              java -jar omicsmatic-<version>.jar mocha --help
              java -jar omicsmatic-<version>.jar multivi --help
              java -jar omicsmatic-<version>.jar scimilarity --help
              java -jar omicsmatic-<version>.jar tosica --help
              java -jar omicsmatic-<version>.jar scpoli --help
              java -jar omicsmatic-<version>.jar discodivas --help
              java -jar omicsmatic-<version>.jar figr --help
              java -jar omicsmatic-<version>.jar archmap --help
              java -jar omicsmatic-<version>.jar influential --help
              java -jar omicsmatic-<version>.jar py-monocle --help
              java -jar omicsmatic-<version>.jar pyarrow --help
              java -jar omicsmatic-<version>.jar tidyverse --help
              java -jar omicsmatic-<version>.jar shapmat --help
              java -jar omicsmatic-<version>.jar moscot --help
              java -jar omicsmatic-<version>.jar microaligner --help
              java -jar omicsmatic-<version>.jar opencomet --help
              java -jar omicsmatic-<version>.jar diana --help
              java -jar omicsmatic-<version>.jar sfaira --help
              java -jar omicsmatic-<version>.jar tissuetag --help
              java -jar omicsmatic-<version>.jar duonovo --help
              java -jar omicsmatic-<version>.jar ngchm --help
              java -jar omicsmatic-<version>.jar sitka --help
              java -jar omicsmatic-<version>.jar adiposoft --help
              java -jar omicsmatic-<version>.jar fish-quant --help
              java -jar omicsmatic-<version>.jar vasometrics --help
              java -jar omicsmatic-<version>.jar thorin --help
              java -jar omicsmatic-<version>.jar camel --help
              java -jar omicsmatic-<version>.jar spot-tracker --help
              java -jar omicsmatic-<version>.jar corneto --help
              java -jar omicsmatic-<version>.jar xenium-view --help
              java -jar omicsmatic-<version>.jar causal-fit --help
              java -jar omicsmatic-<version>.jar signals --help
              java -jar omicsmatic-<version>.jar postcode --help
              java -jar omicsmatic-<version>.jar snvstory --help
              java -jar omicsmatic-<version>.jar snp-polisher --help
              java -jar omicsmatic-<version>.jar mucor --help
              java -jar omicsmatic-<version>.jar gland-roi --help
              java -jar omicsmatic-<version>.jar gpu-atlas --help
              java -jar omicsmatic-<version>.jar tile-projection --help
              java -jar omicsmatic-<version>.jar trap-histo --help
              java -jar omicsmatic-<version>.jar micro-ct --help
              java -jar omicsmatic-<version>.jar pathway-groups --help
              java -jar omicsmatic-<version>.jar cancer-profiles --help
              java -jar omicsmatic-<version>.jar nanowell --help
              java -jar omicsmatic-<version>.jar xenium-nuclei --help
              java -jar omicsmatic-<version>.jar reporter-quant --help
              java -jar omicsmatic-<version>.jar chia-loops --help
              java -jar omicsmatic-<version>.jar imc-prepare --help
              java -jar omicsmatic-<version>.jar mesmer-masks --help
              java -jar omicsmatic-<version>.jar omero-review --help
              java -jar omicsmatic-<version>.jar gencall --help
              java -jar omicsmatic-<version>.jar population-diversity --help
              java -jar omicsmatic-<version>.jar atlas-diagram --help
              java -jar omicsmatic-<version>.jar spin-tracks --help
              java -jar omicsmatic-<version>.jar cohort-ranks --help
              java -jar omicsmatic-<version>.jar prs-validation --help
              java -jar omicsmatic-<version>.jar imputed-panel --help
              java -jar omicsmatic-<version>.jar mutpred2-scores --help
              java -jar omicsmatic-<version>.jar laddr --help
              java -jar omicsmatic-<version>.jar metabolite-masks --help
              java -jar omicsmatic-<version>.jar protein-inference --help
              java -jar omicsmatic-<version>.jar tumor-origin --help
              java -jar omicsmatic-<version>.jar splice-evidence --help
              java -jar omicsmatic-<version>.jar heritability-partition --help
              java -jar omicsmatic-<version>.jar cohort-burden --help
              java -jar omicsmatic-<version>.jar clone-tracking --help
              java -jar omicsmatic-<version>.jar blood-ensemble --help
              java -jar omicsmatic-<version>.jar array-genotyping --help
              java -jar omicsmatic-<version>.jar direct-net --help
              java -jar omicsmatic-<version>.jar stare --help
              java -jar omicsmatic-<version>.jar good-peaks --help
              java -jar omicsmatic-<version>.jar nrsa --help
              java -jar omicsmatic-<version>.jar srapath --help
              java -jar omicsmatic-<version>.jar saffire --help
              java -jar omicsmatic-<version>.jar pretext-view --help
              java -jar omicsmatic-<version>.jar replow --help
              java -jar omicsmatic-<version>.jar varscan --help
              java -jar omicsmatic-<version>.jar lofreq --help
              java -jar omicsmatic-<version>.jar pisces --help
              java -jar omicsmatic-<version>.jar ampliconsuite --help
              java -jar omicsmatic-<version>.jar mutect --help
              java -jar omicsmatic-<version>.jar flagger --help
              java -jar omicsmatic-<version>.jar mitohpc --help
              java -jar omicsmatic-<version>.jar mass-kde2d --help
              java -jar omicsmatic-<version>.jar jtools --help
              java -jar omicsmatic-<version>.jar study-regression --help
              java -jar omicsmatic-<version>.jar pwr --help
              java -jar omicsmatic-<version>.jar parallel-dist --help
              java -jar omicsmatic-<version>.jar gamlss --help
              java -jar omicsmatic-<version>.jar psych --help
              java -jar omicsmatic-<version>.jar nlme --help
              java -jar omicsmatic-<version>.jar bacon --help
              java -jar omicsmatic-<version>.jar epismoker --help
              java -jar omicsmatic-<version>.jar family-fit --help
              java -jar omicsmatic-<version>.jar predixcan --help
              java -jar omicsmatic-<version>.jar ipa --help
              java -jar omicsmatic-<version>.jar pubchem --help
              java -jar omicsmatic-<version>.jar genefu --help
              java -jar omicsmatic-<version>.jar ic10 --help
              java -jar omicsmatic-<version>.jar omics-catalog --help
              java -jar omicsmatic-<version>.jar wg-blimp --help
              java -jar omicsmatic-<version>.jar ls-gkm --help
              java -jar omicsmatic-<version>.jar kipoi-veff2 --help
              java -jar omicsmatic-<version>.jar enformer --help
              java -jar omicsmatic-<version>.jar fusion-reports --help
              java -jar omicsmatic-<version>.jar seqpattern --help
              java -jar omicsmatic-<version>.jar perseus --help
              java -jar omicsmatic-<version>.jar model-compare --help
              java -jar omicsmatic-<version>.jar study-plot --help
              java -jar omicsmatic-<version>.jar flow-plots --help
              java -jar omicsmatic-<version>.jar table-tools --help
              java -jar omicsmatic-<version>.jar pca-project --help
              java -jar omicsmatic-<version>.jar factorial --help
              java -jar omicsmatic-<version>.jar mixed-counts --help
              java -jar omicsmatic-<version>.jar forest-model --help
              java -jar omicsmatic-<version>.jar boost-model --help
              java -jar omicsmatic-<version>.jar boruta --help
              java -jar omicsmatic-<version>.jar study-stats --help
              java -jar omicsmatic-<version>.jar metafor --help
              java -jar omicsmatic-<version>.jar shaprs --help
              java -jar omicsmatic-<version>.jar r2redux --help
              java -jar omicsmatic-<version>.jar poolr --help
              java -jar omicsmatic-<version>.jar rapidopgs --help
              java -jar omicsmatic-<version>.jar smtpred --help
              java -jar omicsmatic-<version>.jar openmx --help
              java -jar omicsmatic-<version>.jar score-trend --help
              java -jar omicsmatic-<version>.jar chemstation --help
              java -jar omicsmatic-<version>.jar burden-table --help
              java -jar omicsmatic-<version>.jar linemodels --help
              java -jar omicsmatic-<version>.jar genesis-m2 --help
              java -jar omicsmatic-<version>.jar qqman --help
              java -jar omicsmatic-<version>.jar loo --help
              java -jar omicsmatic-<version>.jar qvalue --help
              java -jar omicsmatic-<version>.jar pheatmap --help
              java -jar omicsmatic-<version>.jar complexheatmap --help
              java -jar omicsmatic-<version>.jar mast --help
              java -jar omicsmatic-<version>.jar lme4 --help
              java -jar omicsmatic-<version>.jar opencv-image --help
              java -jar omicsmatic-<version>.jar ome-correction --help
              java -jar omicsmatic-<version>.jar matlab-morphology --help
              java -jar omicsmatic-<version>.jar pracma --help
              java -jar omicsmatic-<version>.jar roimatchpub --help
              java -jar omicsmatic-<version>.jar matlab-synapses --help
              java -jar omicsmatic-<version>.jar bgenix --help
              java -jar omicsmatic-<version>.jar impute5 --help
              java -jar omicsmatic-<version>.jar michigan-imputation --help
              java -jar omicsmatic-<version>.jar shapeit4 --help
              java -jar omicsmatic-<version>.jar topmed-imputation --help
              java -jar omicsmatic-<version>.jar bgen-writer --help
              java -jar omicsmatic-<version>.jar peakachu --help
              java -jar omicsmatic-<version>.jar mendelian-randomization --help
              java -jar omicsmatic-<version>.jar ggplot2 --help
              java -jar omicsmatic-<version>.jar temr --help
              java -jar omicsmatic-<version>.jar apex2r --help
              java -jar omicsmatic-<version>.jar apex-qtl --help
              java -jar omicsmatic-<version>.jar ped-sim --help
              java -jar omicsmatic-<version>.jar dorothea --help
              java -jar omicsmatic-<version>.jar snptest --help
              java -jar omicsmatic-<version>.jar aracne-ap --help
              java -jar omicsmatic-<version>.jar viper-activity --help
              java -jar omicsmatic-<version>.jar germline-ibd --help
              java -jar omicsmatic-<version>.jar germline2 --help
              java -jar omicsmatic-<version>.jar matchit --help
              java -jar omicsmatic-<version>.jar ldheatmap --help
              java -jar omicsmatic-<version>.jar contammix --help
              java -jar omicsmatic-<version>.jar image-studio --help
              java -jar omicsmatic-<version>.jar angsd --help
              java -jar omicsmatic-<version>.jar leehom --help
              java -jar omicsmatic-<version>.jar haproh --help
              java -jar omicsmatic-<version>.jar readv2 --help
              java -jar omicsmatic-<version>.jar ibdseq --help
              java -jar omicsmatic-<version>.jar ibis --help
              java -jar omicsmatic-<version>.jar hapne-ibd --help
              java -jar omicsmatic-<version>.jar rareeffect --help
              java -jar omicsmatic-<version>.jar suppa2 --help
              java -jar omicsmatic-<version>.jar caviar --help
              java -jar omicsmatic-<version>.jar ecaviar --help
              java -jar omicsmatic-<version>.jar finemap --help
              java -jar omicsmatic-<version>.jar bin2cell --help
              java -jar omicsmatic-<version>.jar softimpute --help
              java -jar omicsmatic-<version>.jar autocomplete --help
              java -jar omicsmatic-<version>.jar haploreg --help
              java -jar omicsmatic-<version>.jar hts-tools --help
              java -jar omicsmatic-<version>.jar sambamba-tools --help
              java -jar omicsmatic-<version>.jar ldpred2-tools --help
              java -jar omicsmatic-<version>.jar pops-tools --help
              java -jar omicsmatic-<version>.jar pops-original-tools --help
              java -jar omicsmatic-<version>.jar read-align --help
              java -jar omicsmatic-<version>.jar gatk-tools --help
              java -jar omicsmatic-<version>.jar star-tools --help
              java -jar omicsmatic-<version>.jar starsolo-tools --help
              java -jar omicsmatic-<version>.jar bwa-mem2-tools --help
              java -jar omicsmatic-<version>.jar hicpro-tools --help
              java -jar omicsmatic-<version>.jar juicer-tools --help
              java -jar omicsmatic-<version>.jar celltypist-tools --help
              java -jar omicsmatic-<version>.jar genomic-signal --help
              java -jar omicsmatic-<version>.jar track-peaks --help
              java -jar omicsmatic-<version>.jar regenie-tools --help
              java -jar omicsmatic-<version>.jar coordinate-lift --help
              java -jar omicsmatic-<version>.jar feature-counts --help
              java -jar omicsmatic-<version>.jar minimap-tools --help
              java -jar omicsmatic-<version>.jar hisat-tools --help
              java -jar omicsmatic-<version>.jar single-cell-qc --help
              java -jar omicsmatic-<version>.jar cellbender-tools --help
              java -jar omicsmatic-<version>.jar diamond-tools --help
              java -jar omicsmatic-<version>.jar scdrs-tools --help
              java -jar omicsmatic-<version>.jar mtag-tools --help
              java -jar omicsmatic-<version>.jar genesis-tools --help
              java -jar omicsmatic-<version>.jar snprelate-tools --help
              java -jar omicsmatic-<version>.jar cellchat-tools --help
              java -jar omicsmatic-<version>.jar cistarget-tools --help
              java -jar omicsmatic-<version>.jar mrmega-tools --help
              java -jar omicsmatic-<version>.jar magma-tools --help
              java -jar omicsmatic-<version>.jar trimmomatic-tools --help
              java -jar omicsmatic-<version>.jar deep-tools --help
              java -jar omicsmatic-<version>.jar remeta merge --help
              java -jar omicsmatic-<version>.jar smr-screen --help
              java -jar omicsmatic-<version>.jar graftm --help
              java -jar omicsmatic-<version>.jar vina --help
              java -jar omicsmatic-<version>.jar metal-native --help
              java -jar omicsmatic-<version>.jar susie-tools --help
              java -jar omicsmatic-<version>.jar scanpy-tools --help
              java -jar omicsmatic-<version>.jar enrichr-tools --help
              java -jar omicsmatic-<version>.jar gprofiler-tools --help
              java -jar omicsmatic-<version>.jar fusion-tools --help
              java -jar omicsmatic-<version>.jar squidpy-tools --help
              java -jar omicsmatic-<version>.jar smartpca-tools --help
              java -jar omicsmatic-<version>.jar scenic-tools --help
              java -jar omicsmatic-<version>.jar scenicplus-tools --help
              java -jar omicsmatic-<version>.jar impute-tools --help
              java -jar omicsmatic-<version>.jar fastqtl-tools --help
              java -jar omicsmatic-<version>.jar genomicsem-tools --help
              java -jar omicsmatic-<version>.jar prsice-tools --help
              java -jar omicsmatic-<version>.jar genomicsem-prep --help
              java -jar omicsmatic-<version>.jar flowjo-tools --help
              java -jar omicsmatic-<version>.jar mrpresso-tools --help
              java -jar omicsmatic-<version>.jar enrichment-tools --help
              java -jar omicsmatic-<version>.jar favor-annotate --help
              java -jar omicsmatic-<version>.jar fuma-tools --help
              java -jar omicsmatic-<version>.jar trim-galore-reads --help
              java -jar omicsmatic-<version>.jar flash-reads --help
              java -jar omicsmatic-<version>.jar motif-scan --help
              java -jar omicsmatic-<version>.jar fimo-tools --help
              java -jar omicsmatic-<version>.jar genotype-score --help
              java -jar omicsmatic-<version>.jar beagle-tools --help
              java -jar omicsmatic-<version>.jar prs-cs-tools --help
              java -jar omicsmatic-<version>.jar molecular-geometry --help
              java -jar omicsmatic-<version>.jar electrostatic-grid --help
              java -jar omicsmatic-<version>.jar apbs-tools --help
              java -jar omicsmatic-<version>.jar igv-tools --help
              java -jar omicsmatic-<version>.jar unrelated-select --help
              java -jar omicsmatic-<version>.jar saige-tools --help
              java -jar omicsmatic-<version>.jar saige-gene-tools --help
              java -jar omicsmatic-<version>.jar admixture-tools --help
              java -jar omicsmatic-<version>.jar eagle-tools --help
              java -jar omicsmatic-<version>.jar shapeit-tools --help
              java -jar omicsmatic-<version>.jar pal2nal-tools --help
              java -jar omicsmatic-<version>.jar mashr-tools --help
              java -jar omicsmatic-<version>.jar nextflow-tools --help
              java -jar omicsmatic-<version>.jar snakemake-tools --help
              java -jar omicsmatic-<version>.jar snpeff-tools --help
              java -jar omicsmatic-<version>.jar ldak-tools --help
              java -jar omicsmatic-<version>.jar ldsc-tools --help
              java -jar omicsmatic-<version>.jar posthoc-tools --help
              java -jar omicsmatic-<version>.jar snakemake-tools run --help
              java -jar omicsmatic-<version>.jar snakemake-tools verify --help
              java -jar omicsmatic-<version>.jar snakemake-tools replay --help
              java -jar omicsmatic-<version>.jar snakemake-tools benchmark --help
              java -jar omicsmatic-<version>.jar salmon-tools --help
              java -jar omicsmatic-<version>.jar tomtom-tools --help
              java -jar omicsmatic-<version>.jar chromvar-tools --help
              java -jar omicsmatic-<version>.jar gcta-tools --help
              java -jar omicsmatic-<version>.jar acat-tools --help
              java -jar omicsmatic-<version>.jar qtltools-tools --help
              java -jar omicsmatic-<version>.jar broad-gsea-tools --help
              java -jar omicsmatic-<version>.jar twosamplemr-tools --help
              java -jar omicsmatic-<version>.jar peer-tools --help
              java -jar omicsmatic-<version>.jar limma-tools --help
              java -jar omicsmatic-<version>.jar sva-tools --help
              java -jar omicsmatic-<version>.jar tensorqtl-tools --help
              java -jar omicsmatic-<version>.jar skat-tools --help
              java -jar omicsmatic-<version>.jar genomicranges-tools --help
              java -jar omicsmatic-<version>.jar edger-tools --help
              java -jar omicsmatic-<version>.jar edger-normalize --help
              java -jar omicsmatic-<version>.jar deseq2-tools --help
              java -jar omicsmatic-<version>.jar deseq2-normalize --help
              java -jar omicsmatic-<version>.jar signac-tools --help
              java -jar omicsmatic-<version>.jar htseq-tools --help
              java -jar omicsmatic-<version>.jar meme-tools --help
              java -jar omicsmatic-<version>.jar chipseeker-tools --help
              java -jar omicsmatic-<version>.jar monocle-tools --help
              java -jar omicsmatic-<version>.jar cytometry-tools --help
              java -jar omicsmatic-<version>.jar nfcore-tools --help
              java -jar omicsmatic-<version>.jar nfcore-hic210-tools --help
              java -jar omicsmatic-<version>.jar pbmm2-tools --help
              java -jar omicsmatic-<version>.jar nfcore-validation-tools --help
              java -jar omicsmatic-<version>.jar gemma-tools --help
              java -jar omicsmatic-<version>.jar metaxcan-tools --help
              java -jar omicsmatic-<version>.jar iq-tools --help
              java -jar omicsmatic-<version>.jar spectral-library-annotations --help
              java -jar omicsmatic-<version>.jar allcools-region-quantify --help
              java -jar omicsmatic-<version>.jar merqury-tools --help
              java -jar omicsmatic-<version>.jar diffbind-tools --help
              java -jar omicsmatic-<version>.jar ascat-tools --help
              java -jar omicsmatic-<version>.jar rfmix-tools --help
              java -jar omicsmatic-<version>.jar hornet-alleles --help
              java -jar omicsmatic-<version>.jar wasp-tools --help
              java -jar omicsmatic-<version>.jar popcorn-tools --help
              java -jar omicsmatic-<version>.jar graphtyper-tools --help
              java -jar omicsmatic-<version>.jar matrixeqtl-native --help
              java -jar omicsmatic-<version>.jar combat-native --help
              java -jar omicsmatic-<version>.jar flashpca-tools --help
              java -jar omicsmatic-<version>.jar velocyto-tools --help
              java -jar omicsmatic-<version>.jar allcools-posterior --help
              java -jar omicsmatic-<version>.jar contact-insulation --help
              java -jar omicsmatic-<version>.jar diann-tools --help
              java -jar omicsmatic-<version>.jar crossmap-tools --help
              java -jar omicsmatic-<version>.jar crumblr --help
              java -jar omicsmatic-<version>.jar dreamlet --help
              java -jar omicsmatic-<version>.jar variance-partition --help
              java -jar omicsmatic-<version>.jar prophet --help
              java -jar omicsmatic-<version>.jar metaboanalyst --help
              java -jar omicsmatic-<version>.jar seqminer2 --help
              java -jar omicsmatic-<version>.jar seqminer-tss --help
              java -jar omicsmatic-<version>.jar staar --help
              java -jar omicsmatic-<version>.jar metastaar --help
              java -jar omicsmatic-<version>.jar polyfun --help
              java -jar omicsmatic-<version>.jar tradeseq --help
              java -jar omicsmatic-<version>.jar sesame-array --help
              java -jar omicsmatic-<version>.jar strobealign --help
              java -jar omicsmatic-<version>.jar nanopore-qscore --help
              java -jar omicsmatic-<version>.jar cause-mr --help
              java -jar omicsmatic-<version>.jar scds --help
              java -jar omicsmatic-<version>.jar great --help
              java -jar omicsmatic-<version>.jar prscsx --help
              java -jar omicsmatic-<version>.jar rseqc --help
              java -jar omicsmatic-<version>.jar pybigwig --help
              java -jar omicsmatic-<version>.jar tracer --help
              java -jar omicsmatic-<version>.jar beast2 --help
              java -jar omicsmatic-<version>.jar treeannotator --help
              java -jar omicsmatic-<version>.jar lovd --help
              java -jar omicsmatic-<version>.jar deepripe --help
              java -jar omicsmatic-<version>.jar colabfold --help
              java -jar omicsmatic-<version>.jar washu --help
              java -jar omicsmatic-<version>.jar saw --help
              java -jar omicsmatic-<version>.jar cibersortx --help
              java -jar omicsmatic-<version>.jar ggtree --help
              java -jar omicsmatic-<version>.jar ggraph --help
              java -jar omicsmatic-<version>.jar snpad --help
              java -jar omicsmatic-<version>.jar ampliconseq --help
              java -jar omicsmatic-<version>.jar ampliconarchitect --help
              java -jar omicsmatic-<version>.jar hdp --help
              java -jar omicsmatic-<version>.jar intogen --help
              java -jar omicsmatic-<version>.jar warp-exome --help
              java -jar omicsmatic-<version>.jar nanoseq --help
              java -jar omicsmatic-<version>.jar maps --help
              java -jar omicsmatic-<version>.jar gtex-pipeline --help
              java -jar omicsmatic-<version>.jar yak --help
              java -jar omicsmatic-<version>.jar snapatac --help
              java -jar omicsmatic-<version>.jar snapatac2 --help
              java -jar omicsmatic-<version>.jar seak test --help
              java -jar omicsmatic-<version>.jar seak test-native --help
              java -jar omicsmatic-<version>.jar deeprvat prepare --help
              java -jar omicsmatic-<version>.jar deeprvat score --help
              java -jar omicsmatic-<version>.jar deeprvat score-native --help
              java -jar omicsmatic-<version>.jar sccoda aggregate --help
              java -jar omicsmatic-<version>.jar sccoda fit --help
              java -jar omicsmatic-<version>.jar sccoda effects --help
              java -jar omicsmatic-<version>.jar souporcell count --help
              java -jar omicsmatic-<version>.jar souporcell assign --help
              java -jar omicsmatic-<version>.jar souporcell match --help
              java -jar omicsmatic-<version>.jar cellect --help
              java -jar omicsmatic-<version>.jar phewas map-codes --help
              java -jar omicsmatic-<version>.jar gviz --help
              java -jar omicsmatic-<version>.jar msstats --help
              java -jar omicsmatic-<version>.jar sce2g --help
              java -jar omicsmatic-<version>.jar vardict --help
              java -jar omicsmatic-<version>.jar mosdepth --help
              java -jar omicsmatic-<version>.jar cellex specificity --help
              java -jar omicsmatic-<version>.jar cellex prepare --help
              java -jar omicsmatic-<version>.jar cellex score --help
              java -jar omicsmatic-<version>.jar isotwas burden --help
              java -jar omicsmatic-<version>.jar isotwas stagewise --help
              java -jar omicsmatic-<version>.jar igraph --help
              java -jar omicsmatic-<version>.jar msigdbr --help
              java -jar omicsmatic-<version>.jar ancibd --help
              java -jar omicsmatic-<version>.jar schicluster --help
              java -jar omicsmatic-<version>.jar cellprofiler --help
              java -jar omicsmatic-<version>.jar gistic --help
              java -jar omicsmatic-<version>.jar plotsr --help
              java -jar omicsmatic-<version>.jar kin --help
              java -jar omicsmatic-<version>.jar fgbio --help
              java -jar omicsmatic-<version>.jar omnipath --help
              java -jar omicsmatic-<version>.jar mapmycells --help
              java -jar omicsmatic-<version>.jar gwas-e2g-benchmark --help
              java -jar omicsmatic-<version>.jar intervene --help
              java -jar omicsmatic-<version>.jar pycistopic --help
              java -jar omicsmatic-<version>.jar fasttree --help
              java -jar omicsmatic-<version>.jar biostrings --help
              java -jar omicsmatic-<version>.jar bsgenome --help
              java -jar omicsmatic-<version>.jar bigwig-to-wig --help
              java -jar omicsmatic-<version>.jar bigwig-tools --help
              java -jar omicsmatic-<version>.jar stringtie-tools --help
              java -jar omicsmatic-<version>.jar fastp-tools --help
                java -jar omicsmatic-<version>.jar mafft-tools --help
                java -jar omicsmatic-<version>.jar ldstore-tools --help
              java -jar omicsmatic-<version>.jar iqtree-tools --help
              java -jar omicsmatic-<version>.jar repeat-tools --help
              java -jar omicsmatic-<version>.jar idep --help
              java -jar omicsmatic-<version>.jar minimac-tools --help
              java -jar omicsmatic-<version>.jar homer-scan --help
              java -jar omicsmatic-<version>.jar homer-tools --help
              java -jar omicsmatic-<version>.jar pdb2pqr-tools --help
              java -jar omicsmatic-<version>.jar potential-surface --help
              java -jar omicsmatic-<version>.jar pymol-tools --help
              java -jar omicsmatic-<version>.jar plink-tools --help
              java -jar omicsmatic-<version>.jar trim-galore-tools --help
              java -jar omicsmatic-<version>.jar kallisto-tools --help
              java -jar omicsmatic-<version>.jar transcript-import --help
              java -jar omicsmatic-<version>.jar quantile-normalize --help
              java -jar omicsmatic-<version>.jar config --command COMMAND
              java -jar omicsmatic-<version>.jar variant-db --help
              java -jar omicsmatic-<version>.jar variant-annotate --help
              java -jar omicsmatic-<version>.jar variant-consequence --help
              java -jar omicsmatic-<version>.jar variant-tools install alphagenome
              java -jar omicsmatic-<version>.jar variant-score --help
              java -jar omicsmatic-<version>.jar network --help
              java -jar omicsmatic-<version>.jar single-cell --help
              java -jar omicsmatic-<version>.jar spatial --help
              All commands: [--local-config FILE] [--config FILE | --no-config]
              Precedence: built-in defaults < ~/.jlinalg/config.yaml < ./jlinalg.yaml < CLI
              java -jar omicsmatic-<version>.jar censored-regression --help
              java -jar omicsmatic-<version>.jar ordinal-regression --help
              java -jar omicsmatic-<version>.jar rare-events-logit --help
              java -jar omicsmatic-<version>.jar survey-regression --help
              java -jar omicsmatic-<version>.jar --enrichment GO:BP --enrichment-db DIRECTORY
                --input results.csv --input-id probe_id --selection "FDR < 0.05" --out enrichment.tsv
              java -jar omicsmatic-<version>.jar --enrichment GO --download NEW_DIRECTORY
              java -jar omicsmatic-<version>.jar --enrichment GO --help
              java -jar omicsmatic-<version>.jar grm --genotypes cohort.vcf.gz
                --out cohort-grm.tsv [--maf 0.01] [--call-rate 0.95]
              java -jar omicsmatic-<version>.jar rare-score --vcf cohort.vcf.gz
                --pheno phenotype.tsv --id sample --response trait
                --genome-build GRCh38 --out PREFIX
              java -jar omicsmatic-<version>.jar rare-meta --cohorts manifest.tsv
                --genome-build GRCh38 --test single|burden|skat|skat-o|acat-v|acat-o --out PREFIX
              java -jar omicsmatic-<version>.jar conditional-score --cohorts manifest.tsv
                --targets CHR:POS:REF:ALT --condition-on CHR:POS:REF:ALT --out FILE.tsv
              java -jar omicsmatic-<version>.jar confounders --method pca|sva|autosva|peer
                --omics MATRIX [--pheno TABLE --id COLUMN] --factors N|auto --out PREFIX
              java -jar omicsmatic-<version>.jar batch-adjust --method combat --omics MATRIX
                --pheno TABLE --id COLUMN --batch COLUMN --out PREFIX
              java -jar omicsmatic-<version>.jar differential --method limma|voom|negative-binomial
                --omics MATRIX --pheno TABLE --id COLUMN --group COLUMN --out FILE.tsv
              java -jar omicsmatic-<version>.jar ewas-regions --input probes.tsv
                --genome-build GRCh38 --out regions.tsv
              java -jar omicsmatic-<version>.jar multiple-test --method ihw|hierarchy
                --input tests.tsv --out adjusted.tsv
              java -jar omicsmatic-<version>.jar multiple-impute --input TABLE
                --types age:continuous,case:binary --out PREFIX
              java -jar omicsmatic-<version>.jar mi-pool --input estimates.tsv --out pooled.tsv
              java -jar omicsmatic-<version>.jar glm-predict --input TABLE --response Y
                --predictors x1,x2 --family probit --estimand expected --out FILE
              java -jar omicsmatic-<version>.jar iv-regression --input TABLE --response Y
                --endogenous X --instruments Z1,Z2 --out PREFIX
              java -jar omicsmatic-<version>.jar arima-regression --input TABLE --response Y
                --order p,d,q --out PREFIX [--smooth]
              java -jar omicsmatic-<version>.jar meta-analysis
                --cohort NAME=FILE [--cohort NAME=FILE ...] --model fixed|random --out FILE
              java -jar omicsmatic-<version>.jar meta-regression
                --cohort NAME=FILE [--cohort NAME=FILE ...] --moderator-file FILE
                --moderators COLUMN[,COLUMN...] --out FILE
              java -jar omicsmatic-<version>.jar --pheno FILE --id COLUMN
                --formula "y ~ covariates + <omics>" [--omics FILE] --out FILE
              java -jar omicsmatic-<version>.jar ld-db list
              java -jar omicsmatic-<version>.jar ld-db download
                --database NAME [--location DIRECTORY]
              java -jar omicsmatic-<version>.jar mr-instruments search --trait TEXT
              java -jar omicsmatic-<version>.jar mr-instruments download
                --study GCST... --out FILE [--p-threshold 5e-8]
              java -jar omicsmatic-<version>.jar mr-instruments format
                --input FILE --out FILE [--map TARGET=SOURCE,...]
              java -jar omicsmatic-<version>.jar clump --database DIRECTORY
                --instrument FILE --ld-threshold 0.001 --output FILE
              java -jar omicsmatic-<version>.jar mr-xwas --exposure FILE
                --outcome FILE --output FILE --p-threshold X
              java -jar omicsmatic-<version>.jar mr-estimate --input FILE
                [--method ivw-fixed|ivw-random|egger|weighted-median|
                 ivw-generalized-fixed|ivw-generalized-random|egger-generalized|
                 overlap-aware|conditional|all] [--ld MATRIX]
                [--sampling-covariance FILE] [--output FILE] [--plot FILE]
              java -jar omicsmatic-<version>.jar mr-mvmr --input FILE
                --exposures NAME1,NAME2 [--outcome NAME] [--method ivw|egger]
              java -jar omicsmatic-<version>.jar mr-multivariate --input FILE
                --exposures NAME[,NAME...] --outcomes NAME1,NAME2
                --outcome-correlation MATRIX [--method ivw-fixed|ivw-random|presso]
              java -jar omicsmatic-<version>.jar coloc-clpp --xqtl FILE --finngen FILE
              java -jar omicsmatic-<version>.jar pangenie --help
              java -jar omicsmatic-<version>.jar chip-motifs --help
              java -jar omicsmatic-<version>.jar mouse-mapping --help
              java -jar omicsmatic-<version>.jar duplexpipe --help
              java -jar omicsmatic-<version>.jar celloracle --help
              java -jar omicsmatic-<version>.jar sylph --help
              java -jar omicsmatic-<version>.jar flye --help
              java -jar omicsmatic-<version>.jar pilon --help
              java -jar omicsmatic-<version>.jar centrimo --help
              java -jar omicsmatic-<version>.jar gtdbtk --help
              java -jar omicsmatic-<version>.jar winnowmap --help
              java -jar omicsmatic-<version>.jar maxlfq --help
              java -jar omicsmatic-<version>.jar polysolver --help
              java -jar omicsmatic-<version>.jar hla-copy --help
              java -jar omicsmatic-<version>.jar sequenza --help
              java -jar omicsmatic-<version>.jar p042-somatic-qc --help
              java -jar omicsmatic-<version>.jar exome-tmb --help
              java -jar omicsmatic-<version>.jar abi-sds --help
              java -jar omicsmatic-<version>.jar isabl --help
              java -jar omicsmatic-<version>.jar art-illumina --help
              java -jar omicsmatic-<version>.jar immuannot --help
              java -jar omicsmatic-<version>.jar t1k --help
              java -jar omicsmatic-<version>.jar jellyfish --help
              java -jar omicsmatic-<version>.jar vt-prepare --help
              java -jar omicsmatic-<version>.jar rtg-merge --help
              java -jar omicsmatic-<version>.jar rtg-eval --help
              java -jar omicsmatic-<version>.jar dipcall --help
              java -jar omicsmatic-<version>.jar sb-task --help
              java -jar omicsmatic-<version>.jar seven-bridges-qc --help
              java -jar omicsmatic-<version>.jar medaka --help
              java -jar omicsmatic-<version>.jar rerio --help
              java -jar omicsmatic-<version>.jar dorado --help
              java -jar omicsmatic-<version>.jar ccs --help
              java -jar omicsmatic-<version>.jar gvcf-sexcheck --help
              java -jar omicsmatic-<version>.jar bambi --help
              java -jar omicsmatic-<version>.jar read-haps --help
              java -jar omicsmatic-<version>.jar bamqc --help
              java -jar omicsmatic-<version>.jar svimmer --help
              java -jar omicsmatic-<version>.jar ukb-array-index --help
              java -jar omicsmatic-<version>.jar ukb-loci --help
              java -jar omicsmatic-<version>.jar pandas-tables --help
              java -jar omicsmatic-<version>.jar pge-dlpfc --help
              java -jar omicsmatic-<version>.jar heca-fgwas --help
              java -jar omicsmatic-<version>.jar plink-clump --help
              java -jar omicsmatic-<version>.jar plink-meta --help
              java -jar omicsmatic-<version>.jar seurat-module --help
              java -jar omicsmatic-<version>.jar seurat-groups --help
              java -jar omicsmatic-<version>.jar ukb-collapse-meta --help
              java -jar omicsmatic-<version>.jar singlem --help
              java -jar omicsmatic-<version>.jar binchicken --help
              java -jar omicsmatic-<version>.jar coverm --help
              java -jar omicsmatic-<version>.jar checkm2 --help
              java -jar omicsmatic-<version>.jar archaeal-rna --help
              java -jar omicsmatic-<version>.jar chip-zwart --help
              java -jar omicsmatic-<version>.jar hyphy --help
              java -jar omicsmatic-<version>.jar ete3 --help
              java -jar omicsmatic-<version>.jar clapanalysis --help
              java -jar omicsmatic-<version>.jar splitpipe --help
              java -jar omicsmatic-<version>.jar bd-rhapsody --help
              java -jar omicsmatic-<version>.jar human-psm --help
              java -jar omicsmatic-<version>.jar fusionmap --help
              java -jar omicsmatic-<version>.jar mapsplice --help
              java -jar omicsmatic-<version>.jar fusioncatcher --help
              java -jar omicsmatic-<version>.jar cicero-fusion --help
              java -jar omicsmatic-<version>.jar human-fragments --help
              java -jar omicsmatic-<version>.jar human-precursors --help
              java -jar omicsmatic-<version>.jar maxquant-tmt --help
              java -jar omicsmatic-<version>.jar lush-dnaseq --help
              java -jar omicsmatic-<version>.jar shimao --help
              java -jar omicsmatic-<version>.jar seqinr --help
              java -jar omicsmatic-<version>.jar svim-asm --help
              java -jar omicsmatic-<version>.jar flexidot --help
              java -jar omicsmatic-<version>.jar crop-sv --help
              java -jar omicsmatic-<version>.jar mummer --help
              java -jar omicsmatic-<version>.jar survivor --help
              java -jar omicsmatic-<version>.jar pbsv --help
              java -jar omicsmatic-<version>.jar longread-qc --help
              java -jar omicsmatic-<version>.jar atlas-fastq --help
              java -jar omicsmatic-<version>.jar jaffa --help
              java -jar omicsmatic-<version>.jar stainedglass --help
              java -jar omicsmatic-<version>.jar pretext-map --help
              java -jar omicsmatic-<version>.jar alistat --help
              java -jar omicsmatic-<version>.jar nanofilt --help
              java -jar omicsmatic-<version>.jar rustybam --help
              java -jar omicsmatic-<version>.jar samblaster --help
              java -jar omicsmatic-<version>.jar modcalls --help
              java -jar omicsmatic-<version>.jar coloc-signals --help
              java -jar omicsmatic-<version>.jar coloc-abf --request FILE
              java -jar omicsmatic-<version>.jar coloc-abf --verify DIRECTORY
              java -jar omicsmatic-<version>.jar susie --summary FILE --ld FILE
                --sample-size N --out FILE
              java -jar omicsmatic-<version>.jar coloc --trait1 FILE
                --trait2 FILE --out FILE
              java -jar omicsmatic-<version>.jar mediation --input FILE
                --outcome Y --treatment X --mediator M --out FILE
              java -jar omicsmatic-<version>.jar beta-regression --input FILE
                --response COLUMN [--mean COLUMNS] [--precision COLUMNS]
              java -jar omicsmatic-<version>.jar penalized-regression --input FILE
                --response COLUMN --predictors COLUMNS
                --model ridge|lasso|elastic-net

            Core options:
              New source-build workflows (use COMMAND --help):
                ldsc                       Heritability and genetic correlation
                twas / pwas                Genetically predicted molecular tests
                genomic-factor             Genetic factor and conditional SNP tests
                score-train / score-apply   Train, apply, and evaluate prediction scores

              --omics FILE                 CSV/TSV, VCF, BCF, or BGEN matrix
              --pheno FILE                 Observation-by-variable CSV/TSV
              --id COLUMN                  Phenotype sample-ID column; omics
                                           scans use the ID intersection
              --formula FORMULA            R-style fixed/random formula
              --model auto|ols|lmm|glm|glmm|cox
              --family gaussian|binomial|probit|binomial-probit|poisson|gamma|
                       inverse-gaussian|quasi-binomial|quasi-poisson
              --link LINK                 Restate the family's canonical link;
                                          noncanonical overrides are unavailable
              --grm FILE|PREFIX           Labeled dense matrix or GCTA prefix
              --individual-id COLUMN      Phenotype-to-GRM/pedigree ID
                                           (defaults to --id)
              --pedigree FILE             Pedigree table for a matching
                                           (1|individual-id) formula term
              --pedigree-id COLUMN        Pedigree individual ID column
              --sire-id COLUMN            Pedigree sire/parent-1 ID column
              --dam-id COLUMN             Pedigree dam/parent-2 ID column
              --pedigree-family-id COLUMN Disambiguates duplicate member IDs;
                                           unique raw IDs and exact family:id
                                           values match, ambiguous raw IDs fail
                                           Absent IDs become unrelated
                                           singletons; zero file matches fail
              --variance-components auto|refit|null-model
                                           auto uses per-feature refits for
                                           numeric mixed scans and a null model
                                           only for genotype LMM scans
              --ties efron|breslow         Cox tied-event method
              --conditional-gwas-summary  Add efficient-score columns, covariance blocks and null metadata
              --score-genome-build NAME   Required reference build for score export
              --score-block-size N        Complete covariance per block (default 64, maximum 512)
              --condition-on IDS          Comma-separated variant IDs or CHR:POS:REF:ALT; refit null locally
              --df auto|satterth|kr
              --out FILE                   .csv writes CSV; other suffixes
                                           write TSV. Log defaults to FILE.log

            Streaming and reproducibility:
              --block-size auto|N           Default uses JVM heap headroom
                                           and available scan threads
              --threads N
              --backend POLICY              preferred (default), cholmod, gpu,
                                            cuda, opencl, vulkan, onemkl,
                                            openblas, auto, or cpu
              --resume                    Existing/partial results cannot yet be verified; use a new output
              --checkpoint-every N
              --log FILE
              --no-log
                                         Logs include UTC start/finish and
                                         readable elapsed runtime. Other
                                         subcommands use OUT.log or logs/.
              --dry-run                  Print the resolved general analysis
                                         plan and stop before model fitting
              --explain                  Print that plan, then continue fitting
                                         (singular; --explains is invalid)
              --overwrite

            Filtering and processing:
              --min-maf X --max-maf X --min-mac X --max-mac X  (minimum MAC defaults to 20)
              --max-marker-missing X --min-info X
              --genotype-kind auto|hard_calls|imputed|sequenced
              --min-hwe-p X --hwe-filter-scope all|controls|cases
              --binary-test efficient-score|firth-lrt|exact-conditional (genotype binomial GLM)
              --firth-max-iterations N --firth-tolerance X
              --exact-strata-column NAME   Declared categorical stratum term in formula
              --exact-max-states N --exact-max-work N
              --exact-effect-max-parameters N (0 retains exact P values without effects)
                                           Exact autosomal biallelic hard-call HWE;
                                           unavailable requested QC fails that variant
              --hwe-sample-file FILE        Optional independent QC panel intersected with analyzed samples
              --min-missingness-p X         Optional case/control missingness Fisher filter
              --missingness-max-states N    Exact conditional state bound (default 100000)
              --autosomes-only             Keep known human chromosomes 1-22
              --human-ploidy-region autosomes|par|x_nonpar_xx|x_nonpar_xy|y_nonpar_xy
              --human-ploidy-build GRCh37|GRCh38 --ploidy-samples FILE
                                           Local id/chromosome_complement table (XX/XY)
              --haploid-source-scale observed|haploid|diploid (default observed)
              --invalid-ploidy-calls error|missing --unknown-ploidy-samples error|exclude
                                           One independent OLS/GLM contrast; physical allele copies
                                           and local audits. PAR uses X coordinates. Haploid HWE undefined.
              --transform SPEC             Row-wise <omics> stages, left to right
                Built-ins: identity(), winsor(...), winsor_mad(k=4),
                log1p(), log(offset=...), zscore(), int(), mvalue(epsilon=...)
                Guide: https://robbyjo.github.io/OmicsMatic/vignettes/omics-transforms.html
              --transform-plugin JAR       Trusted Java transform provider
              --omics-type auto|gwas|ewas|expression|proteomics|generic
              --adjust-omics NAME=FILE      Mapped adjustment matrix; repeat for multiple sources
              --adjust-map FILE             CSV/TSV: feature_id,source,adjustment_id
              --adjust-transform NAME=SPEC  Transform one adjustment source; repeat for stages
              --omics-response              Fit omics ~ phenotype + covariates + mapped features
                                            Formula still names phenotype on the left; Gaussian only
                                            Adjusted scans refit OLS/GLM/LMM/GLMM on complete cases
              --annot FILE --annot-id COLUMN --annot-cols c1,c2,...
              --case-value VALUE --control-value VALUE
              Phenotype rows missing any model variable are omitted.

            LD reference databases:
              ld-db list                  Show freely available choices
              ld-db download              Download and install a choice
              --database NAME             Required database identifier
              --location DIRECTORY        Install directory; default is .

            MR instrument preparation:
              mr-linked                   Quality-aware exact/proxy single-signal MR
              mr-instruments search       Find downloadable GWAS by trait
              mr-instruments download     Stream significant MR candidates
              mr-instruments format       Normalize user GWAS/QTL columns

            LD clumping:
              clump --database DIRECTORY --instrument FILE --output FILE
              --population PANEL          AFR, AMR, EAS, EUR (default), or SAS
              --clump-kb N                Window in kilobases; default 10000
              --ld-threshold X            LD r-squared cutoff; default 0.001
              --p-threshold X             Index p-value cutoff; default 1
              --overwrite                 Replace an existing output file

            Parallel xWAS MR:
              mr-xwas --exposure FILE --outcome FILE --output FILE
              --p-threshold X             Retain screening p <= X
              --threads N                 Bounded exposure-outcome workers
              --pair-block-size N         Maximum resident pair evaluations
              Run mr-xwas --help for log-scale thresholds and table columns.

            Joint-model MR terminology:
              mr-mvmr                    Multiple exposures, exactly one outcome
              mr-multivariate            One or more exposures, multiple correlated outcomes
              mr-xwas                    Parallel independent exposure-outcome pairs; not a joint model
            """;
    }
}
