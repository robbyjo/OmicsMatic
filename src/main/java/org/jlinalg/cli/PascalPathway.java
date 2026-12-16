/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.IOException;
import java.io.InputStream;
import java.io.InputStreamReader;
import java.io.OutputStream;
import java.nio.charset.CharacterCodingException;
import java.nio.charset.Charset;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.security.DigestInputStream;
import java.security.MessageDigest;
import java.util.zip.GZIPInputStream;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.math3.distribution.ChiSquaredDistribution;
import org.apache.commons.math3.special.Gamma;

/** Pascal chi-square pathway integration for precomputed gene and optional fused-unit scores. */
final class PascalPathway {
    private PascalPathway() {}

    record Gene(String id, String chr, int start, int end, double p) {
        // The stable p-value sort starts with this Java HashSet iteration in upstream Pascal.
        @Override public int hashCode() {
            return 31 * (31 * (31 + chr.hashCode()) + id.hashCode()) + start;
        }
    }
    record Scores(LinkedHashMap<String,Gene> genes, boolean coordinates, int absent) {}
    record UnitSet(Set<Gene> members, List<Gene> components, List<Gene> meta, int missingMeta) {}
    record PathResult(String name, int listed, int scored, int background, int units, int fused,
                      int missingMeta, double statistic, double p, double stableP) {}
    private static final Comparator<Gene> POSITION = Comparator.comparing(Gene::chr)
            .thenComparingInt(Gene::start).thenComparingInt(Gene::end).thenComparing(Gene::id,String.CASE_INSENSITIVE_ORDER);
    private static final ChiSquaredDistribution ONE = new ChiSquaredDistribution(1);

    static void run(Map<String,String> opt, Path out, Map<String,Object> manifest, List<String> warnings) throws Exception {
        Path scorePath = PascalNative.input(opt,"scores"), setPath = PascalNative.input(opt,"sets");
        String background = opt.getOrDefault("background","all");
        if (!Set.of("all","sets").contains(background)) throw new IOException("Choose --background all or sets");
        boolean hasMeta = opt.containsKey("meta-scores");
        int distance = Integer.parseInt(opt.getOrDefault("fusion-distance-bp",hasMeta?"1000000":"-1"));
        if (distance < -1 || (distance >= 0) != hasMeta)
            throw new IOException("Use --meta-scores with a nonnegative fusion distance, or use -1 to disable fusion");
        Scores scores = loadScores(scorePath);
        if (scores.genes.isEmpty()) throw new IOException("No usable single-gene scores");
        Scores meta = hasMeta ? loadScores(PascalNative.input(opt,"meta-scores")) : new Scores(new LinkedHashMap<>(),false,0);
        if (hasMeta && !scores.coordinates) throw new IOException("Genomic chromosome/start/end are required to determine fused genes");
        if (scores.absent+meta.absent>0) warnings.add((scores.absent+meta.absent)+" missing single or meta-gene scores were omitted.");
        if (!hasMeta) warnings.add("Gene fusion is disabled. Supply genuine meta-gene scores and a fusion distance to account for nearby pathway genes.");
        Charset encoding = switch (opt.getOrDefault("sets-encoding","utf-8").toLowerCase(Locale.ROOT)) {
            case "utf-8" -> StandardCharsets.UTF_8;
            case "iso-8859-1" -> StandardCharsets.ISO_8859_1;
            default -> throw new IOException("Choose --sets-encoding utf-8 or iso-8859-1");
        };
        String libraryName = setPath.getFileName().toString().toLowerCase(Locale.ROOT);
        boolean gmt = libraryName.endsWith(".gmt") || libraryName.endsWith(".gmt.gz");
        MessageDigest digest = MessageDigest.getInstance("SHA-256");
        var sets = loadSets(setPath, encoding, gmt, libraryName.endsWith(".gz"), digest);
        manifest.put("gene_sets_sha256", HexFormat.of().formatHex(digest.digest()));
        manifest.put("gene_sets_encoding", encoding.name());
        var universe = new HashSet<Gene>();
        if (background.equals("all")) universe.addAll(scores.genes.values());
        var matched = new LinkedHashMap<String,Set<Gene>>();
        var unknown = new HashSet<String>();
        for (var entry : sets.entrySet()) {
            var genes = new HashSet<Gene>();
            for (String id : entry.getValue()) {
                Gene gene = scores.genes.get(id);
                if (gene == null) unknown.add(id);
                else {
                    genes.add(gene);
                    if (background.equals("sets")) universe.add(gene);
                }
            }
            matched.put(entry.getKey(),genes);
        }
        if (universe.isEmpty()) throw new IOException("No scored genes available for the selected ranking background");
        var ordered = new ArrayList<>(universe);
        // Without genomic fields the source hash cannot be reconstructed. Use declared file order for ties.
        if (!scores.coordinates) {
            var index = new HashMap<String,Integer>();
            for (String id : scores.genes.keySet()) index.put(id,index.size());
            ordered.sort(Comparator.comparingInt(g->index.get(g.id)));
        }
        var uniqueScores = new HashSet<Double>();
        int ties = 0;
        for (Gene g:ordered) if (!uniqueScores.add(g.p)) ties++;
        if (ties>0 && !scores.coordinates) warnings.add(ties+" repeated p-values use score-file order. Supply original genomic gene rows to reconstruct Pascal's hash iteration for ties.");
        if (!unknown.isEmpty()) warnings.add(unknown.size()+" pathway gene IDs have no usable score. Check identifiers and the score background.");
        var quantiles = new HashMap<Integer,double[]>();
        var common = ranks(ordered,quantiles);
        var results = new ArrayList<PathResult>();
        int empty = 0, missingMeta = 0;
        for (var entry : matched.entrySet()) {
            String name = entry.getKey();
            Set<Gene> members = entry.getValue();
            UnitSet units = hasMeta ? fuse(members,meta.genes,distance) : new UnitSet(members,List.of(),List.of(),0);
            Map<Gene,Double> rank = common;
            int nBackground = ordered.size();
            if (!units.meta.isEmpty()) {
                var removed = new HashSet<>(units.components);
                var within = new ArrayList<Gene>();
                for (Gene g : ordered) if (!removed.contains(g)) within.add(g);
                within.addAll(units.meta);
                rank = ranks(within,quantiles);
                nBackground = within.size();
            }
            int df = units.members.size();
            double q = 0, p = Double.NaN, stable = Double.NaN;
            for (Gene g : units.members) q += rank.get(g);
            if (df>0) {
                p = 1-new ChiSquaredDistribution(df).cumulativeProbability(q);
                stable = Gamma.regularizedGammaQ(df*0.5,q*0.5);
            } else empty++;
            missingMeta += units.missingMeta;
            results.add(new PathResult(name,sets.get(name).size(),members.size(),nBackground,df,units.meta.size(),
                    units.missingMeta,q,p,stable));
        }
        if (missingMeta>0) warnings.add(missingMeta+" pathway fusion groups lacked a meta-gene score. They were omitted from those sets. Check the fusion distance and score IDs.");
        if (empty>0) warnings.add(empty+" gene sets had no testable members. Their result is NA.");
        results.sort(Comparator.comparingDouble(PathResult::p));
        try (var t=VariantScoreAnalysis.output(out,"pathways.tsv","pathway","listed_genes","scored_genes","background_units",
                "tested_units","fused_units","unscored_fusions","chi_square","df","pvalue","stable_upper_pvalue")) {
            for (PathResult r:results) t.printRecord(r.name,r.listed,r.scored,r.background,r.units,r.fused,r.missingMeta,
                    r.units>0?r.statistic:"NA",r.units,r.units>0?r.p:"NA",r.units>0?r.stableP:"NA");
        }
        try (var t=VariantScoreAnalysis.output(out,"gene-ranks.tsv","gene_id","pvalue","rank","rank_fraction","rank_chi_square")) {
            var sorted=new ArrayList<>(ordered); sorted.sort(Comparator.comparingDouble(Gene::p));
            for (int i=0;i<sorted.size();i++) {
                Gene g=sorted.get(i);
                t.printRecord(g.id,g.p,i+1,(i+1.0)/(sorted.size()+1.0),common.get(g));
            }
        }
        manifest.put("background",background); manifest.put("fusion_distance_bp",distance);
        manifest.put("original_simple_gene_rank_background",ordered.size());manifest.put("tied_single_gene_values",ties);
        manifest.put("pathways",sets.size());manifest.put("gene_set_format",gmt?"gmt":"pascal");
    }

    private static Map<Gene,Double> ranks(List<Gene> list, Map<Integer,double[]> cache) {
        var sorted=new ArrayList<>(list);
        sorted.sort(Comparator.comparingDouble(Gene::p));
        double[] values=cache.computeIfAbsent(list.size(),n->{
            double[] x=new double[n];
            for (int i=0;i<n;i++) x[i]=ONE.inverseCumulativeProbability(1-(i+1.0)/(n+1.0));
            return x;
        });
        var ranks=new HashMap<Gene,Double>();
        for (int i=0;i<sorted.size();i++) ranks.put(sorted.get(i),values[i]);
        return ranks;
    }

    private static UnitSet fuse(Set<Gene> members, Map<String,Gene> scores, int distance) {
        var sorted=new ArrayList<>(members); sorted.sort(POSITION);
        var accepted=new HashSet<Gene>();
        var components=new ArrayList<Gene>();
        var meta=new HashSet<Gene>();
        int missing=0;
        for (int i=0;i<sorted.size();) {
            int j=i+1;
            while (j<sorted.size() && sorted.get(j).chr.equals(sorted.get(j-1).chr)
                    && (long)sorted.get(j).start-distance<=sorted.get(j-1).end) j++;
            if (j==i+1) accepted.add(sorted.get(i));
            else {
                List<Gene> group=sorted.subList(i,j);
                var id=new StringJoiner("_","meta_","");
                for (Gene g:group) id.add(g.id);
                Gene found=scores.get(id.toString());
                if (found==null) missing++;
                else {
                    int end=group.stream().mapToInt(Gene::end).max().orElseThrow();
                    Gene fused=new Gene(found.id,group.get(0).chr,group.get(0).start,end,found.p);
                    components.addAll(group);meta.add(fused);accepted.add(fused);
                }
            }
            i=j;
        }
        return new UnitSet(accepted,components,new ArrayList<>(meta),missing);
    }

    private static Scores loadScores(Path file) throws IOException {
        var genes=new LinkedHashMap<String,Gene>();
        var ids=new HashSet<String>();
        int missing=0;
        try (var r=FollowupSupport.textReader(file)) {
            var h=PascalNative.header(r.readLine(),"gene_id","pvalue");
            boolean coords=h.containsKey("chromosome")||h.containsKey("start")||h.containsKey("end");
            if (coords && !h.keySet().containsAll(List.of("chromosome","start","end"))) throw new IOException("Provide chromosome, start and end together in "+file);
            for (String s;(s=r.readLine())!=null;) {
                String[] f=s.split("\\t",-1);
                if (f.length!=h.size()) throw new IOException("Wrong number of gene score fields in "+file);
                String id=f[h.get("gene_id")],text=f[h.get("pvalue")];
                if(id.isBlank() || !ids.add(id)) throw new IOException("Blank or duplicate gene ID "+id);
                if(Set.of("NA","NaN",".","").contains(text)){missing++;continue;}
                double p=FollowupSupport.finite(text,"gene pvalue");
                if(p<0 || p>1) throw new IOException("Gene pvalue outside [0,1] for "+id);
                String chr=coords?f[h.get("chromosome")]:"";
                int start=coords?Integer.parseInt(f[h.get("start")]):0;
                int end=coords?Integer.parseInt(f[h.get("end")]):0;
                if(coords&&(chr.isBlank() || end<start)) throw new IOException("Invalid genomic interval for "+id);
                genes.put(id,new Gene(id,chr,start,end,p));
            }
            return new Scores(genes,coords,missing);
        }
    }

    private static Map<String,List<String>> loadSets(Path path, Charset encoding, boolean gmt,
                                                     boolean gzip, MessageDigest digest) throws IOException {
        var result=new LinkedHashMap<String,List<String>>();
        try (var raw = new DigestInputStream(Files.newInputStream(path), digest);
             InputStream content = gzip ? new GZIPInputStream(raw) : raw;
             var r = new BufferedReader(new InputStreamReader(content, encoding.newDecoder()))) {
            for(String s;(s=r.readLine())!=null;) {
                if (s.isBlank()) continue;
                String[] f=s.split("\\t",-1);
                int first=gmt?2:1;
                if(f[0].isBlank()||f.length<first) throw new IOException("Invalid gene set line in "+path);
                var members=new LinkedHashSet<String>();
                for(int i=first;i<f.length;i++) if(!f[i].isBlank()) members.add(f[i]);
                if(result.putIfAbsent(f[0],new ArrayList<>(members))!=null) throw new IOException("Duplicate pathway "+f[0]);
            }
            // Include any bytes beyond the end of the gzip stream in the supplied file's digest.
            raw.transferTo(OutputStream.nullOutputStream());
        } catch (CharacterCodingException ex) {
            throw new IOException("Cannot decode " + path + " as " + encoding.name()
                    + ". Verify the source encoding and use --sets-encoding iso-8859-1 for a Latin-1 library", ex);
        }
        if(result.isEmpty()) throw new IOException("Gene set database is empty");
        return result;
    }
}
