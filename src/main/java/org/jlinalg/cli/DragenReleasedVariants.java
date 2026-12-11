/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedWriter;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;

final class DragenReleasedVariants {
    private DragenReleasedVariants() {}

    private static final String HELP = """
            dragen released-variants --study P208|P222 --input SUPPLEMENT.xlsx --out NEW [--max-af FRACTION]
            P208 reads Table S4 and defaults to max_AF < 0.001. P222 reads Sheet1 (Table S3) and
            defaults to gnomAD_max < 0.005. A tab-separated export with the original header also works.
            summary.tsv counts source observations, distinct hg38 sites and genes. rows.tsv preserves
            each observation, its published classifications, AF and strict cutoff decision.
            The input tables contain already-selected variants, without the underlying trio QC fields.
            """;

    private record Schema(String sheet, String chromosome, String gene, String af, double threshold) {}
    private static final Schema CP = new Schema("Table S4", "CHROM", "Gene", "max_AF", 0.001);
    private static final Schema PRKCI = new Schema("Sheet1", "CHR", "SYMBOL", "gnomAD_max", 0.005);
    private record Site(String chromosome, long pos, String ref, String alt) {}
    private record Group(String category, String label) implements Comparable<Group> {
        public int compareTo(Group other) {
            int order = category.compareTo(other.category);
            return order == 0 ? label.compareTo(other.label) : order;
        }
    }
    private static final class Counts {
        long observations, missing, zero, below, equal, above;
        final Set<Site> sites = new HashSet<>(), selectedSites = new HashSet<>();
        final Set<String> genes = new HashSet<>(), selectedGenes = new HashSet<>();

        void add(Site site, String gene, double af, double cutoff) {
            observations++;
            sites.add(site);
            genes.add(gene);
            if (Double.isNaN(af)) { missing++; return; }
            if (af == 0) zero++;
            if (af < cutoff) {
                below++;
                selectedSites.add(site);
                selectedGenes.add(gene);
            } else if (af == cutoff) {
                equal++;
            } else {
                above++;
            }
        }
    }

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || (args.length == 1 && Set.of("help", "-h", "--help").contains(args[0]))) {
            out.print(HELP);
            return 0;
        }
        try {
            var options = FollowupSupport.options(args, Set.of("input", "study", "out", "max-af"));
            return VariantScoreAnalysis.execute("DRAGEN", "released-variants", options, out, err,
                    (dir, manifest, warnings) -> analyze(options, dir, manifest, warnings));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See dragen released-variants --help.");
            return 2;
        }
    }

    private static void analyze(Map<String,String> options, Path dir, Map<String,Object> manifest,
                                List<String> warnings) throws IOException {
        String study = FollowupSupport.required(options, "study");
        Schema schema = switch (study) {
            case "P208" -> CP;
            case "P222" -> PRKCI;
            default -> throw new IllegalArgumentException("Choose --study P208 or P222");
        };
        double cutoff = FollowupSupport.number(options, "max-af", schema.threshold);
        if (cutoff < 0 || cutoff > 1) throw new IllegalArgumentException("--max-af must be a fraction in [0,1]");
        Path input = Path.of(FollowupSupport.required(options, "input"));
        if (!Files.isRegularFile(input))
            throw new VariantScoreAnalysis.Unavailable("Supply the journal supplementary XLSX or its tab-separated worksheet export with --input");
        Map<Group,Counts> groups = new TreeMap<>();
        groups.put(new Group("all", "all"), new Counts());
        try (var output = Files.newBufferedWriter(dir.resolve("rows.tsv"))) {
            output.write("source_row\tchrom\tpos_hg38\tref\talt\tgene\tcohort\tvariant_class\tinheritance\tprotein_change\treported_af\tbelow_cutoff\n");
            var reader = new ReleasedRows(schema, cutoff, groups, output);
            if (input.getFileName().toString().toLowerCase(Locale.ROOT).endsWith(".xlsx")) {
                try (var workbook = new DeepRipeWorkbook(input)) { workbook.rows(schema.sheet, reader::accept); }
            } else {
                try (var lines = FollowupSupport.textReader(input)) {
                    String line;
                    int number = 0;
                    while ((line = lines.readLine()) != null) reader.accept(++number, List.of(line.split("\t", -1)));
                }
            }
            if (reader.header.isEmpty()) throw new IOException("Missing original column header in " + schema.sheet);
        }
        try (var summary = Files.newBufferedWriter(dir.resolve("summary.tsv"))) {
            summary.write("group_type\tgroup\tobservations\tdistinct_sites\tdistinct_genes\tmissing_af\tzero_af\tbelow_cutoff\tat_cutoff\tabove_cutoff\tbelow_distinct_sites\tbelow_distinct_genes\n");
            for (var entry : groups.entrySet()) {
                var c = entry.getValue();
                var g = entry.getKey();
                summary.write(String.join("\t", g.category, g.label, Long.toString(c.observations),
                        Integer.toString(c.sites.size()), Integer.toString(c.genes.size()), Long.toString(c.missing),
                        Long.toString(c.zero), Long.toString(c.below), Long.toString(c.equal), Long.toString(c.above),
                        Integer.toString(c.selectedSites.size()), Integer.toString(c.selectedGenes.size())) + "\n");
            }
        }
        warnings.add("Post-selection table. Review the cohort and inheritance columns before attributing observations "
                + "to DRAGEN. Genotype, read evidence, caller sensitivity and precision require original trio data.");
        if (groups.get(new Group("all", "all")).missing > 0)
            warnings.add("Missing frequencies have an NA decision. Obtain the source frequency to assess these observations.");
        manifest.put("study", study);
        manifest.put("worksheet", schema.sheet);
        manifest.put("frequency_column", schema.af);
        manifest.put("exclusive_max_af", cutoff);
        if (manifest.get("input_sha256") instanceof Map<?,?> hashes
                && !FollowupSupport.hash(input).equals(hashes.get("input")))
            throw new IOException("Input changed while reading. Retry with a stable workbook");
    }

    private static final class ReleasedRows {
        final Schema schema;
        final double cutoff;
        final Map<Group,Counts> groups;
        final BufferedWriter output;
        final Map<String,Integer> header = new HashMap<>();

        ReleasedRows(Schema schema, double cutoff, Map<Group,Counts> groups, BufferedWriter output) {
            this.schema = schema;
            this.cutoff = cutoff;
            this.groups = groups;
            this.output = output;
        }

        void accept(int n, List<String> cells) throws IOException {
            if (cells.stream().allMatch(String::isBlank)) return;
            if (header.isEmpty()) {
                if (cells.get(0).startsWith(schema == CP ? "Table S4" : "Table S3")
                        && cells.stream().filter(s -> !s.isBlank()).count() == 1) return;
                for (int i=0; i<cells.size(); i++) {
                    String column = cells.get(i);
                    if (!column.isBlank() && header.put(column, i) != null)
                        throw new IOException("Duplicate header '" + column + "'");
                }
                var required = new ArrayList<>(List.of(schema.chromosome, "POS (hg38)", "REF", "ALT", schema.gene, schema.af));
                required.addAll(schema == CP ? List.of("Cohort", "variant.class.denovolyzeR") : List.of("Inheritance", "AminoAcid"));
                for (String col : required) if (!header.containsKey(col))
                    throw new IOException("Missing column '" + col + "' in " + schema.sheet);
                return;
            }
            String chr = field(cells, schema.chromosome), pos = field(cells, "POS (hg38)");
            String ref = field(cells, "REF"), alt = field(cells, "ALT"), gene = field(cells, schema.gene);
            long position;
            try { position = Long.parseLong(pos); }
            catch (NumberFormatException e) { throw new IOException("Invalid hg38 position at source row " + n); }
            if (position < 1 || chr.isBlank() || ref.isBlank() || alt.isBlank() || gene.isBlank())
                throw new IOException("Missing variant or gene at source row " + n);
            String cohort = "", variant = "", inheritance = "", change = "";
            if (schema == CP) {
                cohort = field(cells, "Cohort");
                variant = field(cells, "variant.class.denovolyzeR");
            } else {
                inheritance = field(cells, "Inheritance");
                change = field(cells, "AminoAcid");
            }
            String sourceAf = field(cells, schema.af);
            double af = Double.NaN;
            if (!Set.of("", ".", "NA", "N/A").contains(sourceAf)) {
                try { af = Double.parseDouble(sourceAf); }
                catch (NumberFormatException e) { throw new IOException("Invalid " + schema.af + " at source row " + n); }
                if (!Double.isFinite(af) || af < 0 || af > 1) throw new IOException("Invalid " + schema.af + " at source row " + n);
            }
            Site site = new Site(chr, position, ref, alt);
            groups.get(new Group("all", "all")).add(site, gene, af, cutoff);
            if (schema == CP) {
                add("cohort", cohort, site, gene, af);
                add("variant_class", variant, site, gene, af);
            } else {
                add("inheritance", inheritance, site, gene, af);
            }
            String decision = Double.isNaN(af) ? "NA" : Boolean.toString(af < cutoff);
            output.write(String.join("\t", Integer.toString(n), chr, pos, ref, alt, gene, cohort, variant,
                    inheritance, change, sourceAf, decision) + "\n");
        }

        String field(List<String> cells, String key) throws IOException {
            int i = header.get(key);
            String value = i < cells.size() ? cells.get(i) : "";
            if (value.indexOf('\t') >= 0 || value.indexOf('\r') >= 0 || value.indexOf('\n') >= 0)
                throw new IOException("Tab or line break inside source field '" + key + "'");
            return value;
        }

        void add(String type, String label, Site site, String gene, double af) {
            groups.computeIfAbsent(new Group(type, label), key -> new Counts()).add(site, gene, af, cutoff);
        }
    }
}
