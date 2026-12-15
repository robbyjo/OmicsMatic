/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;

final class GgdistStudyValues {
    private GgdistStudyValues() {}
    static final Set<String> OPTIONS = Set.of("manifest","metric","out","include-promoters");
    private static final Map<String,Double> THRESHOLDS = Map.of("multiome_powerlaw_v3",0.177,"scATAC_powerlaw_v3",0.174);
    private static final Set<String> DATASETS = Set.of("BMMC22","PBMC9","Islets");
    private record Input(String dataset,String cluster,String model,Path file) {}
    private record Region(String chr,long start,long end) {}
    private record Pair(Region region,String gene) {}
    private record Distance(Pair pair,double distance) {}

    private static List<Input> inputs(Path file) throws IOException {
        var result = new ArrayList<Input>();
        var seen = new HashSet<List<String>>();
        try (var reader = GwasE2gTsv.open(file)) {
            var header = GenomeStudioInputs.header(reader,file);
            var cols = header.names();
            int dataset = GgdistData.column(cols,"dataset"), cluster = GgdistData.column(cols,"biosample");
            int model = GgdistData.column(cols,"model"), path = GgdistData.column(cols,"file");
            try (var records = header.format().parse(reader)) {
                for (var row : records) {
                    GgdistData.size(row,cols.size());
                    String d = row.get(dataset), c = row.get(cluster), m = row.get(model);
                    if (d.equals("islets")) d = "Islets"; // Dataset spelling in Supplementary Table 6.
                    if (!DATASETS.contains(d) || c.equals("BMMC22_ID2_hi_myeloid_prog")) continue;
                    if (c.isBlank() || !THRESHOLDS.containsKey(m) || row.get(path).isBlank())
                        throw new IOException("Supply biosample, an original P153 model name and a prediction file for each selected row");
                    if (!seen.add(List.of(d,c,m))) throw new IOException("Duplicate dataset, biosample and model in the manifest");
                    result.add(new Input(d,c,m,file.getParent().resolve(row.get(path)).normalize()));
                }
            }
        }
        if (result.isEmpty()) throw new IOException("No eligible P153 model inputs for BMMC22, PBMC9 or Islets");
        return result;
    }
    private enum Metric {
        enh_region_size, log10_dist_to_tss, dist_to_tss, num_enh_per_gene, num_gene_per_enh;
        boolean distance() { return this == dist_to_tss || this == log10_dist_to_tss; }
        boolean counts() { return this == num_enh_per_gene || this == num_gene_per_enh; }
    }
    static void run(Map<String,String> o, Path dir, Map<String,Object> manifest,List<String> warnings) throws Exception {
        Path path = GgdistData.file(o,"manifest",manifest);
        Metric metric = Metric.valueOf(o.getOrDefault("metric","dist_to_tss"));
        boolean includePromoters = FollowupSupport.bool(o,"include-promoters",false);
        var inputs = inputs(path);
        var audit = new ArrayList<Map<String,Object>>();
        long count = 0;
        try (var values = VariantScoreAnalysis.output(dir,"values.tsv","model","cluster","value")) {
            for (Input input : inputs) {
                if (!Files.isRegularFile(input.file()))
                    throw new VariantScoreAnalysis.Unavailable("Restore the prediction file for " + input.model() + " / " + input.cluster() + " at " + input.file());
                Map<String,Object> sample = measure(input,metric,includePromoters,values);
                audit.add(sample);
                count += (long)sample.get("observations");
            }
        }
        manifest.put("metric",metric.name()); manifest.put("include_promoters",includePromoters);
        manifest.put("score_thresholds",THRESHOLDS); manifest.put("samples",audit); manifest.put("observations",count);
        if (count == 0) warnings.add("No predictions passed the selected model thresholds and promoter filter. Review the sample manifest.");
    }
    private static Map<String,Object> measure(Input input,Metric metric,boolean promoters,
                                             VariantScoreAnalysis.TableWriter output) throws IOException {
        // Each distinct() operates within a single biosample and model.
        Set<Region> regions = new HashSet<>();
        Set<Pair> pairs = new HashSet<>();
        Set<Distance> distances = new HashSet<>();
        var genes = new TreeMap<String,Integer>();
        var enhancers = new TreeMap<Region,Integer>(Comparator.comparing(Region::chr)
                .thenComparingLong(Region::start).thenComparingLong(Region::end));
        long read = 0, passed = 0, emitted = 0;
        double threshold = THRESHOLDS.get(input.model());
        try (var reader = GwasE2gTsv.open(input.file())) {
            var header = GenomeStudioInputs.header(reader,input.file());
            var c = header.names();
            int score = GgdistData.column(c,"E2G.Score.qnorm"), cls = promoters ? -1 : GgdistData.column(c,"class");
            int chr = GgdistData.column(c,"chr"), start = GgdistData.column(c,"start"), end = GgdistData.column(c,"end");
            int gene = metric == Metric.enh_region_size ? -1 : GgdistData.column(c,"TargetGene");
            int distance = metric.distance() ? GgdistData.column(c,"distance") : -1;
            try (var rows = header.format().parse(reader)) {
                for (var row : rows) {
                    read++;
                    GgdistData.size(row,c.size());
                    if (!(GgdistData.number(row.get(score)) >= threshold)) continue;
                    if (!promoters) {
                        String category = row.get(cls);
                        if (category.isEmpty() || category.equals("NA") || category.equals("promoter")) continue;
                    }
                    passed++;
                    Region region = new Region(row.get(chr),Long.parseLong(row.get(start)),Long.parseLong(row.get(end)));
                    if (region.chr().isBlank() || region.start() < 0 || region.end() < region.start())
                        throw new IOException("Invalid enhancer coordinates on prediction row " + read);
                    if (metric == Metric.enh_region_size) {
                        if (!regions.add(region)) continue;
                        output.printRecord(input.model(),input.cluster(),region.end() - region.start());
                    } else {
                        Pair pair = new Pair(region,row.get(gene));
                        if (metric.counts()) {
                            if (pairs.add(pair)) {
                                if (metric == Metric.num_enh_per_gene) genes.merge(pair.gene(),1,Integer::sum);
                                else enhancers.merge(region,1,Integer::sum);
                            }
                            continue;
                        }
                        double bp = GgdistData.number(row.get(distance));
                        if (!distances.add(new Distance(pair,bp))) continue;
                        double val = metric == Metric.log10_dist_to_tss ? Math.log10(bp) : bp;
                        output.printRecord(input.model(),input.cluster(),val);
                    }
                    emitted++;
                }
            } catch (NumberFormatException ex) {
                throw new IOException("Invalid numeric prediction field in " + input.file().getFileName() + " at data row " + read,ex);
            }
        }
        Collection<Integer> counts = metric == Metric.num_enh_per_gene ? genes.values() : enhancers.values();
        for (int n : counts) { output.printRecord(input.model(),input.cluster(),n); emitted++; }
        return Map.of("dataset",input.dataset(),"biosample",input.cluster(),"model",input.model(),
                "source_sha256",FollowupSupport.hash(input.file()),"read_records",read,"passing_records",passed,"observations",emitted);
    }
}
