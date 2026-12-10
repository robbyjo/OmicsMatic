/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.regex.Pattern;

final class MoscoverPanelCli {
    private MoscoverPanelCli() {}

    private static final Set<String> GENES = Set.of("SRY", "RPS4Y1", "ZFY", "AMELY", "TBL1Y",
            "PRKY", "USP9Y", "DDX3Y", "UTY", "TMSB4Y", "NLGN4Y", "KDM5D", "EIF1AY", "RPS4Y2");
    private static final Pattern ATTRIBUTE = Pattern.compile("(?:^|;)\\s*(gene_name|gene_biotype)\\s+\"([^\"]+)\"");
    record Interval(String chrom, int start, int end) {
        String bed() { return chrom + "\t" + start + "\t" + end; }
    }
    private record Gene(String name, int start, int end) {
        boolean includes(int pos) { return start <= pos && pos <= end; }
    }

    static int run(String op, String[] tail, PrintStream out, PrintStream err) {
        boolean selecting = op.equals("select-targets");
        if (tail.length == 1 && Set.of("help", "-h", "--help").contains(tail[0])) {
            out.println(selecting ? """
                    moscovery select-targets --capture BED --gtf FILE[.gz] --out NEW
                    Use a GRCh38 capture BED with chrY and an Ensembl GRCh38 gene GTF with Y.
                    targets.bed contains capture intervals whose two endpoints are in the selected gene spans.
                    """ : """
                    moscovery match-controls --targets BED --candidates TSV --reference FASTA --out NEW [--fai FILE]
                    Supply three-column chrY targets, an ordered mCA table (CHR,start,end,n_gain,n_loss),
                    and an indexed GRCh38 FASTA. Reads interval endpoints as one-based inclusive for GC.
                    Produces regions.bed for mosdepth and five-column groups.bed for normalization.
                    """);
            return 0;
        }
        try {
            var opts = FollowupSupport.options(tail, selecting ? Set.of("out","capture","gtf")
                    : Set.of("out","targets","candidates","reference","fai"));
            return VariantScoreAnalysis.execute("moscovery", op, opts, out, err, (dir, manifest, warnings) -> {
                if (selecting) select(opts, dir, manifest, warnings);
                else MoscoverMatchControls.match(opts, dir, manifest, warnings);
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See moscovery " + op + " --help.");
            return 2;
        }
    }

    static Path input(Map<String,String> opts, String key) throws IOException {
        Path path = Path.of(FollowupSupport.required(opts, key));
        if (!Files.isRegularFile(path)) throw new VariantScoreAnalysis.Unavailable("Supply a readable --" + key + " file: " + path);
        return path;
    }

    static Interval interval(String chrom, String start, String end) throws IOException {
        try {
            int left = Integer.parseInt(start), right = Integer.parseInt(end);
            if (chrom.isBlank() || left < 0 || right <= left) throw new NumberFormatException();
            return new Interval(chrom, left, right);
        } catch (NumberFormatException ex) {
            throw new IOException("Invalid interval " + chrom + " " + start + " " + end);
        }
    }

    private static void select(Map<String,String> opts, Path dir, Map<String,Object> manifest,
                               List<String> warnings) throws IOException {
        Path capture = input(opts, "capture"), gtf = input(opts, "gtf");
        var genes = new ArrayList<Gene>();
        var names = new HashSet<String>();
        try (var in = FollowupSupport.textReader(gtf);
             var table = VariantScoreAnalysis.output(dir, "genes.tsv", "gene", "start", "end")) {
            for (String line; (line = in.readLine()) != null;) {
                if (!line.startsWith("Y\t")) continue;
                String[] f = line.split("\t", -1);
                if (f.length != 9) throw new IOException("Expected nine GTF fields for Y");
                if (!f[2].equals("gene")) continue;
                String name = "", biotype = "";
                var attributes = ATTRIBUTE.matcher(f[8]);
                while (attributes.find()) {
                    if (attributes.group(1).equals("gene_name")) name = attributes.group(2);
                    else biotype = attributes.group(2);
                }
                if (!GENES.contains(name) || !biotype.equals("protein_coding")) continue;
                var locus = interval("Y", f[3], f[4]);
                if (locus.start <= 2781479 || locus.end >= 56887903) continue;
                genes.add(new Gene(name, locus.start, locus.end));
                names.add(name);
                table.printRecord(name, locus.start, locus.end);
            }
        }
        if (genes.isEmpty()) throw new IOException("No qualifying Y genes. Check Ensembl GRCh38 annotation, contig Y and gene attributes");
        if (names.size() < GENES.size()) warnings.add("The GTF contains " + names.size()
                + " of the 14 selected genes inside the study bounds. Check annotation release and gene attributes.");
        int tested = 0, retained = 0;
        try (var in = FollowupSupport.textReader(capture); var bed = Files.newBufferedWriter(dir.resolve("targets.bed"))) {
            for (String line; (line = in.readLine()) != null;) {
                if (!line.startsWith("chrY\t")) continue;
                String[] f = line.split("\t", 4);
                if (f.length < 3) throw new IOException("Expected at least three capture BED fields");
                var locus = interval(f[0], f[1], f[2]);
                tested++;
                // Both endpoints belong to the union, even if they lie in different selected genes.
                if (genes.stream().anyMatch(g -> g.includes(locus.start))
                        && genes.stream().anyMatch(g -> g.includes(locus.end))) {
                    bed.write(locus.bed() + "\n");
                    retained++;
                }
            }
        }
        if (retained == 0) throw new IOException("No captured Y targets. Check chrY naming and GRCh38 coordinates");
        manifest.put("gtf_sha256", FollowupSupport.hash(gtf));
        manifest.put("capture_sha256", FollowupSupport.hash(capture));
        manifest.put("selected_gene_names", names.stream().sorted().toList());
        manifest.put("capture_y_intervals", tested);
        manifest.put("selected_intervals", retained);
    }
}
