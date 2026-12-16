/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.variant.variantcontext.VariantContext;
import htsjdk.variant.vcf.VCFFileReader;
import java.io.BufferedWriter;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;

import static org.jlinalg.cli.FollowupSupport.*;

final class XpClrExport {
    private XpClrExport() {}
    private static final String HELP = """
            xpclr export-text --vcf FILE --samples-a FILE --samples-b FILE --chr CONTIG --out NEW_DIRECTORY
              [--target harding|chen] [--map FILE | --rrate MORGANS_PER_BASE]
              [--output-chr LABEL] [--require-phased true|false]
            Writes map.snp, pop-a.geno, pop-b.geno and sample-order.tsv in the output directory.
            Use a one-ID-per-line roster for each population. A is the object, B the reference.
            The map header is CHROM POS MORGAN or CHROM POS CM (tab-separated). Markers bracket each variant.
            Without a map the default rate is 1e-8 M/bp. The Chen executable requires a numeric chromosome.
            Harding uses -1 for missing alleles, Chen uses 9. Phase is never inferred.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) { out.print(HELP); return 0; }
        try {
            var opts = options(args, Set.of("vcf","samples-a","samples-b","chr","target","map","rrate","output-chr","require-phased","out"));
            return VariantScoreAnalysis.execute("XPCLR","export-text",opts,out,err,
                    (dir,manifest,warnings) -> export(opts,dir,manifest,warnings));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See xpclr export-text --help.");
            return 2;
        }
    }

    private static List<String> roster(Path path) throws IOException {
        Set<String> ids = new LinkedHashSet<>();
        try (var in = textReader(path)) {
            for (String line; (line = in.readLine()) != null;) {
                String id = line.strip();
                if (id.isEmpty()) continue;
                if (id.chars().anyMatch(Character::isWhitespace) || !ids.add(id))
                    throw new IOException("Provide one unique sample per line in " + path.getFileName());
            }
        }
        if (ids.isEmpty()) throw new IOException("Empty sample roster " + path.getFileName());
        return List.copyOf(ids);
    }

    private static final class Counts {
        long exported, excluded, missing, unphased;
    }

    private static void export(Map<String,String> opts, Path dir, Map<String,Object> manifest, List<String> warnings) throws IOException {
        String chr = required(opts,"chr"), label = opts.getOrDefault("output-chr",chr);
        String target = opts.getOrDefault("target","harding");
        if (!Set.of("harding","chen").contains(target)) throw new IOException("Choose --target harding or chen");
        boolean chen = target.equals("chen"), phased = bool(opts,"require-phased",false);
        if (label.isBlank() || label.chars().anyMatch(Character::isWhitespace)) throw new IOException("Supply a single chromosome label");
        if (chen && (!label.matches("[1-9][0-9]{0,9}") || Long.parseLong(label) > Integer.MAX_VALUE))
            throw new IOException("Chen XP-CLR requires a positive integer chromosome. Supply an explicit --output-chr mapping.");
        if (opts.containsKey("map") && opts.containsKey("rrate")) throw new IOException("Choose one genetic map or one constant rate");
        double rate = number(opts,"rrate",1e-8);
        if (rate <= 0) throw new IOException("The recombination rate must be positive");
        Path vcf = Path.of(required(opts,"vcf")), a = Path.of(required(opts,"samples-a")), b = Path.of(required(opts,"samples-b"));
        var digests = new LinkedHashMap<String,String>();
        digests.put("vcf",hash(vcf)); digests.put("samples_a",hash(a)); digests.put("samples_b",hash(b));
        var popA = roster(a);
        var popB = roster(b);
        if (!Collections.disjoint(popA,popB)) throw new IOException("The two population rosters overlap");
        XpClrGeneticMap map = null;
        if (opts.containsKey("map")) {
            Path path = Path.of(required(opts,"map"));
            digests.put("map",hash(path));
            map = XpClrGeneticMap.read(path,chr);
        }
        var counts = new Counts();
        try (var reader = new VCFFileReader(vcf,false);
             var snp = Files.newBufferedWriter(dir.resolve("map.snp"));
             var ga = Files.newBufferedWriter(dir.resolve("pop-a.geno"));
             var gb = Files.newBufferedWriter(dir.resolve("pop-b.geno"))) {
            var samples = new HashSet<>(reader.getFileHeader().getGenotypeSamples());
            for (var group : List.of(popA,popB)) for (String sample : group)
                if (!samples.contains(sample)) throw new IOException("Unknown VCF sample " + sample);
            int prior = 0;
            for (VariantContext site : reader) {
                if (!site.getContig().equals(chr)) continue;
                String ref = site.getReference().getDisplayString();
                String alt = site.isBiallelic() ? site.getAlternateAllele(0).getDisplayString() : "";
                if (!ref.matches("[ACGTNacgtn]+") || !alt.matches("[ACGTNacgtn]+") || (chen && !site.isSNP())) {
                    counts.excluded++;
                    continue;
                }
                int pos = site.getStart();
                if (pos <= prior) throw new IOException("Duplicate or unordered exported position " + chr + ":" + pos + ". Resolve the input order and repeated sites.");
                double g = map == null ? pos * rate : map.at(pos);
                if (!Double.isFinite(g)) throw new IOException("Nonfinite genetic position at " + pos);
                String id = site.hasID() ? site.getID() : chr + ":" + pos + ":" + ref + ":" + alt;
                if (id.chars().anyMatch(Character::isWhitespace)) throw new IOException("Whitespace in variant identifier at " + pos);
                snp.write(String.join("\t",id,label,Double.toString(g),Integer.toString(pos),ref,alt));
                snp.write('\n');
                writeGroup(ga,site,popA,chen ? "9" : "-1",phased,counts);
                writeGroup(gb,site,popB,chen ? "9" : "-1",phased,counts);
                prior = pos;
                counts.exported++;
            }
        }
        if (counts.exported == 0) throw new VariantScoreAnalysis.Unavailable("No supported biallelic variants on " + chr + ". Check the contig and allele representation");
        try (var samples = VariantScoreAnalysis.output(dir,"sample-order.tsv","population","sample","first_allele_column","second_allele_column")) {
            for (String group : List.of("A","B")) {
                var ids = group.equals("A") ? popA : popB;
                for (int i=0; i<ids.size(); i++) samples.printRecord(group,ids.get(i),2*i+1,2*i+2);
            }
        }
        manifest.put("input_sha256",digests); manifest.put("target",target);
        manifest.put("input_chromosome",chr); manifest.put("output_chromosome",label);
        manifest.put("genetic_distance_source",map == null ? "physical position times " + rate + " Morgan/bp" : "linear interpolation between supplied map markers in Morgans");
        manifest.put("exported_variants",counts.exported); manifest.put("excluded_allele_records",counts.excluded);
        manifest.put("missing_alleles",counts.missing); manifest.put("unphased_heterozygotes",counts.unphased);
        if (counts.excluded > 0) warnings.add("Excluded " + counts.excluded + " records outside the target allele format. Check multiallelic and symbolic variants; the Chen profile exports SNPs.");
        if (counts.unphased > 0) warnings.add("Exported " + counts.unphased + " unphased heterozygotes in VCF allele order. Choose unphased LD weighting for these inputs.");
        if (!chen && counts.exported == 1) warnings.add("The original Harding text reader cannot reshape a one-row genotype file correctly. Supply at least two exported sites for a text scan.");
    }

    private static void writeGroup(BufferedWriter w, VariantContext site, List<String> group, String missing,
                                   boolean requirePhase, Counts count) throws IOException {
        boolean first = true;
        for (String id : group) {
            var gt = site.getGenotype(id);
            if (gt == null || (gt.getPloidy() != 2 && !(gt.getPloidy() == 1 && !gt.isCalled() && !gt.isMixed())))
                throw new IOException("Expected a diploid GT for " + id + " at " + site.getContig() + ":" + site.getStart());
            if (gt.getPloidy() == 2 && gt.isHet() && !gt.isPhased() && !gt.isMixed()) {
                if (requirePhase) throw new IOException("Unphased heterozygote in " + id + " at " + site.getStart() + ". Phase these calls or use unphased weighting.");
                count.unphased++;
            }
            for (int i=0; i<2; i++) {
                if (!first) w.write(' ');
                first = false;
                if (gt.getPloidy() != 2 || gt.getAllele(i).isNoCall()) {
                    w.write(missing); count.missing++;
                } else {
                    int allele = site.getAlleleIndex(gt.getAllele(i));
                    if (allele != 0 && allele != 1) throw new IOException("Invalid biallelic GT at " + site.getStart());
                    w.write(allele == 0 ? '0' : '1');
                }
            }
        }
        // The Chen executable counts the newline token after the last space.
        if (missing.equals("9")) w.write(' ');
        w.write('\n');
    }
}
