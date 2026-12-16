/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Path;
import java.util.*;
import org.jlinalg.cli.AnalysisFileSupport.Pin;
import org.jlinalg.cli.SniparData.*;
import org.jlinalg.genetics.PlinkBedDataset;
import org.jlinalg.stats.NumpyRandomState;
import static org.jlinalg.cli.FollowupSupport.required;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** R023 full-sibling identity by descent from the authors' BED and KING workflow. */
final class SniparCli {
    private SniparCli() {}

    private static final String HELP = """
            snipar ibd --bed PREFIX --king KING.kin0 --out NEW
              [--qc r023|prefiltered] [--p-error 0.00045] [--min-length 0.01]
              [--seed 1] [--states yes|no]
            Infer IBD segments and map-length sharing for KING ID1/ID2 rows with InfType FS.
            Supply one PLINK prefix for sorted autosomes with cM in BIM column 3.
            For separate files use --bed chr@ --chromosomes 1,2 or --chromosomes all.
            R023 filters all samples on MAF, missingness and HWE before sibling QC.
            See docs/snipar.md for assumptions, coverage and reproducibility.
            SKIP3. Restore missing inputs or map. FAIL2. Correct IDs, QC, ordering or LD.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            if (!args[0].equals("ibd")) throw new IllegalArgumentException("Use snipar ibd");
            var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),
                    Set.of("bed","king","chromosomes","out","seed","p-error","min-length","states","qc"));
            return VariantScoreAnalysis.execute("snipar","ibd",opts,out,err,
                    (dir,m,w) -> analyze(opts,dir,m,w));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See snipar --help.");
            return 2;
        }
    }

    private static Map<Integer,Path> prefixes(Map<String,String> opts) {
        String template = required(opts,"bed");
        if (!template.contains("@")) {
            if (opts.containsKey("chromosomes"))
                throw new IllegalArgumentException("--chromosomes requires an @ in --bed");
            return Map.of(0,Path.of(template).toAbsolutePath().normalize());
        }
        String selected = required(opts,"chromosomes");
        var inputs = new TreeMap<Integer,Path>();
        String[] ids = selected.equals("all")
                ? java.util.stream.IntStream.rangeClosed(1,22).mapToObj(Integer::toString).toArray(String[]::new)
                : selected.split(",",-1);
        for (String id : ids) {
            Path prefix = Path.of(template.replace("@",id)).toAbsolutePath().normalize();
            if (inputs.put(SniparData.chromosome(id),prefix) != null)
                throw new IllegalArgumentException("Repeated chromosome " + id);
        }
        return inputs;
    }

    private static void analyze(Map<String,String> opts, Path dir, Map<String,Object> manifest,
                                List<String> warnings) throws Exception {
        double error = FollowupSupport.number(opts,"p-error",0.00045);
        double minCm = FollowupSupport.number(opts,"min-length",0.01);
        String qc = opts.getOrDefault("qc","r023"), states = opts.getOrDefault("states","no");
        if (error < 0 || error >= 0.01 || minCm < 0)
            throw new IOException("Require 0 <= p-error < 0.01 and nonnegative min-length in cM");
        if (!Set.of("r023","prefiltered").contains(qc) || !Set.of("yes","no").contains(states))
            throw new IOException("Use --qc r023|prefiltered and --states yes|no");
        long seed = Long.parseLong(opts.getOrDefault("seed","1"));
        var rng = new NumpyRandomState(seed);
        manifest.put("model",Map.of("source_version","snipar 0.0.25","qc",qc,"error_probability",error,
                "minimum_segment_cm",minCm,"ld_seed",seed,"summary_denominator","sum of called segment lengths"));
        var inputs = prefixes(opts);
        var hashes = new LinkedHashMap<String,String>();
        manifest.put("snipar_input_sha256",hashes);
        Pin king = AnalysisFileSupport.input(opts,"king");
        hashes.put("king",king.sha256());
        List<Pair> requested = SniparData.readPairs(king.path());
        List<Pair> eligible = null;
        List<SniparReport.Totals> totals = new ArrayList<>();
        List<Integer> analyzed = new ArrayList<>();
        try (var seg = output(dir,"segments.tsv","ID1","ID2","IBDType","Chr","start_coordinate",
                     "stop_coordinate","startSNP","stopSNP","length");
             var markers = output(dir,"markers.tsv","CHR","SNP","BP","CM","A1_FREQ","L2","WEIGHT");
             var sharing = output(dir,"sharing.tsv","ID1","ID2","SCOPE","N_CHR","SNPS","JOINT_CALLS",
                     "IBD0_CM","IBD1_CM","IBD2_CM","SPAN_CM","COVERED_CM","SHARING_CM",
                     "IBD0_BP","IBD1_BP","IBD2_BP","SPAN_BP","COVERED_BP","SHARING_BP");
             var counts = output(dir,"qc.tsv","CHR","STUDY_EXCLUDED","SIBLING_EXCLUDED","RETAINED",
                     "PAIRS","SIBLINGS","EXPANDED_ROWS","LD_DRAW");
             var matrix = states.equals("yes") ? output(dir,"states.tsv","ID1","ID2","CHR","SNP","RAW","IBD") : null) {
            var report = new SniparReport(seg,markers,sharing,counts,matrix);
            for (var entry : inputs.entrySet()) {
                Path prefix = entry.getValue();
                List<Pin> pins = new ArrayList<>();
                for (String extension : List.of(".bed",".bim",".fam")) {
                    Pin pin = Pin.read(Path.of(prefix+extension));
                    hashes.put(entry.getKey()+extension,pin.sha256());
                    pins.add(pin);
                }
                try (var bed = PlinkBedDataset.open(prefix,Set.of());
                     var reader = FollowupSupport.textReader(pins.get(1).path())) {
                    Samples samples = SniparData.match(requested,bed.samples());
                    if (eligible == null) {
                        eligible = samples.pairs();
                        if (eligible.size() < requested.size())
                            warnings.add("WARNING. Excluded " + (requested.size()-eligible.size())
                                    + " incomplete full-sibling pairs. Check KING IDs against FAM.");
                        for (int i = 0; i < eligible.size(); i++) totals.add(new SniparReport.Totals());
                    } else if (!eligible.equals(samples.pairs())) {
                        throw new IOException("Complete pairs differ among chromosomes. Harmonize FAM and KING IIDs");
                    }
                    long ordinal = 0;
                    Block block = null;
                    for (String line; (line = reader.readLine()) != null;) {
                        if (line.isBlank()) continue;
                        String[] row = line.strip().split("\\s+");
                        if (row.length != 6) throw new IOException("Expected six BIM fields");
                        int chr = SniparData.chromosome(row[0]);
                        if (entry.getKey() != 0 && chr != entry.getKey())
                            throw new IOException("BIM chromosome disagrees with --chromosomes for " + prefix);
                        if (block == null || chr != block.chromosome) {
                            if (block != null) {
                                if (chr < block.chromosome) throw new IOException("Sort BIM and BED by chromosome and position");
                                report.analyze(block,samples,totals,rng,error,minCm);
                            }
                            block = new Block(chr);
                            analyzed.add(chr);
                        }
                        block.add(row,bed.readPackedRow(ordinal++),samples,bed.samples().size(),qc.equals("r023"));
                    }
                    if (block == null || ordinal != bed.variantCount()) throw new IOException("Check BED/BIM marker counts");
                    report.analyze(block,samples,totals,rng,error,minCm);
                }
                for (Pin pin : pins) pin.check();
            }
            king.check();
            if (analyzed.size() < 22)
                warnings.add("WARNING. ALL covers " + analyzed.size()
                        + " of 22 autosomes. Supply all 22 for genome-wide sharing.");
            for (int i = 0; i < totals.size(); i++) totals.get(i).write(sharing,eligible.get(i),"ALL");
        }
        manifest.put("chromosomes",analyzed);
        manifest.put("complete_pairs",totals.size());
    }
}
