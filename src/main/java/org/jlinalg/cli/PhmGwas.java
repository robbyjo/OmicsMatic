/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.Path;
import java.util.*;
import htsjdk.samtools.util.SortingCollection;
import org.apache.commons.csv.CSVRecord;

/** Convert allele-labelled aggregate GWAS effects to PHM's sorted input. */
final class PhmGwas {
    private PhmGwas() {}
    static final Set<String> OPTIONS = Set.of("input", "format", "build", "se-method", "sort", "invalid", "out");
    static final String HELP = """
            phm prepare-gwas --input STUDY.tsv[.gz] --format go2025|boer2021|canonical
              --build GRCh37|GRCh38 --out NEW [--sort true|false] [--invalid fail|skip]
              The two GO portal formats require GRCh37. Canonical requires chrom,pos,variant,beta,se,
              other_allele,effect_allele. Output gwas.tsv retains the source ID and explicit alleles.
              Sites must be autosomal, 1-based and coordinate-sorted; --sort true sorts on disk as needed.
              go2025 defaults to --se-method upstream-ci: abs(log(OR_U95)-abs(log(OR)))/1.96.
              go2025 alternatives are ci-width (both 95% limits/3.92 on log scale) and beta-p (two-sided P).
              boer2021 uses beta-p; canonical uses reported SE. --invalid skip writes rejected source rows
              to rejected.tsv. Use the same build, strand convention and allele representation for LD and TSS.
            """;

    private record Layout(String chrom, String pos, String variant, String effect, String other, String beta,
                          String se, String odds, String upper, String lower, String p) {}
    private static final Layout GO = new Layout("CHR","POS","CPTID","EA","NEA",null,null,"OR","OR_U95","OR_L95","P");
    private static final Layout BOER = new Layout("Chromosome","Position","SNPID","EffectAllele","AlternateAllele",
            "EffectSize.Beta",null,null,null,null,"Pvalue");
    private static final Layout CANONICAL = new Layout("chrom","pos","variant","effect_allele","other_allele",
            "beta","se",null,null,null,null);

    private record Row(int chrom, int pos, long source, String variant, String other, String effect,
                       double beta, double se) {
        void print(VariantScoreAnalysis.TableWriter out) throws IOException {
            out.printRecord(chrom,pos,variant,beta,se,other,effect,chrom + ":" + pos + ":" + other + ":" + effect);
        }
    }
    private static final Comparator<Row> ORDER = Comparator.comparingInt(Row::chrom)
            .thenComparingInt(Row::pos).thenComparingLong(Row::source);

    private static final class Codec implements SortingCollection.Codec<Row> {
        private DataInputStream in;
        private DataOutputStream out;
        public Codec clone() { return new Codec(); }
        public void setInputStream(InputStream input) { in = new DataInputStream(input); }
        public void setOutputStream(OutputStream output) { out = new DataOutputStream(output); }
        private void writeText(String value) throws IOException {
            byte[] b = value.getBytes(StandardCharsets.UTF_8);
            out.writeInt(b.length);
            out.write(b);
        }
        private String readText() throws IOException {
            byte[] b = new byte[in.readInt()];
            in.readFully(b);
            return new String(b,StandardCharsets.UTF_8);
        }
        public void encode(Row v) {
            try {
                out.writeByte(v.chrom()); out.writeInt(v.pos()); out.writeLong(v.source());
                writeText(v.variant()); writeText(v.other()); writeText(v.effect());
                out.writeDouble(v.beta()); out.writeDouble(v.se());
            } catch (IOException ex) { throw new UncheckedIOException(ex); }
        }
        public Row decode() {
            try {
                int chrom = in.read();
                if (chrom < 0) return null;
                return new Row(chrom,in.readInt(),in.readLong(),readText(),readText(),readText(),in.readDouble(),in.readDouble());
            } catch (IOException ex) { throw new UncheckedIOException(ex); }
        }
    }

    private static String[] required(Layout layout, String method) throws IOException {
        var fields = new ArrayList<>(List.of(layout.chrom(),layout.pos(),layout.variant(),layout.effect(),layout.other()));
        fields.add(layout.beta() == null ? layout.odds() : layout.beta());
        switch (method) {
            case "upstream-ci" -> fields.add(layout.upper());
            case "ci-width" -> { fields.add(layout.upper()); fields.add(layout.lower()); }
            case "beta-p" -> fields.add(layout.p());
            case "reported" -> fields.add(layout.se());
            default -> throw new IOException("Unknown --se-method " + method);
        }
        if (fields.contains(null)) throw new IOException("The selected format cannot supply --se-method " + method);
        return fields.toArray(String[]::new);
    }

    private static double positive(CSVRecord row, String field) throws IOException {
        double x = PhmTables.number(row,field);
        if (!(x > 0)) throw new IOException(field + " must be positive");
        return x;
    }

    private static String identifier(CSVRecord r, String field) throws IOException {
        String s = PhmTables.field(r,field);
        if (s.equals(".") || s.equalsIgnoreCase("NA") || s.chars().anyMatch(Character::isWhitespace))
            throw new IOException("Missing or malformed " + field);
        return s;
    }

    private static Row convert(CSVRecord r, Layout l, String method) throws IOException {
        int chrom = PhmTables.chrom(PhmTables.field(r,l.chrom()));
        if (chrom == 0) throw new IOException("Expected an autosomal chromosome 1 through 22");
        int pos = PhmTables.positive(PhmTables.field(r,l.pos()),l.pos());
        String variant = identifier(r,l.variant());
        String other = identifier(r,l.other()).toUpperCase(Locale.ROOT);
        String effect = identifier(r,l.effect()).toUpperCase(Locale.ROOT);
        if (effect.equals(other) || effect.contains(",") || other.contains(","))
            throw new IOException("Require two distinct biallelic effect and other allele fields");
        double beta = l.odds() == null ? PhmTables.number(r,l.beta()) : Math.log(positive(r,l.odds()));
        double se;
        switch (method) {
            case "upstream-ci" -> se = Math.abs(Math.log(positive(r,l.upper())) - Math.abs(beta)) / 1.96;
            case "ci-width" -> {
                double upper = positive(r,l.upper()), lower = positive(r,l.lower());
                if (upper <= lower) throw new IOException("Require increasing lower and upper odds-ratio confidence limits");
                se = (Math.log(upper) - Math.log(lower)) / 3.92;
            }
            case "beta-p" -> {
                double p = PhmTables.number(r,l.p());
                if (!(p > 0 && p < 1) || beta == 0)
                    throw new IOException("Cannot recover positive SE from beta and two-sided P; supply reported SE");
                double z = jdistlib.Normal.quantile(Math.log(p) - Math.log(2),0,1,true,true);
                se = Math.abs(beta / z);
            }
            case "reported" -> se = positive(r,l.se());
            default -> throw new IOException("Unknown --se-method " + method);
        }
        if (!(se > 0) || !Double.isFinite(se))
            throw new IOException("The selected method produced a zero or nonfinite SE; inspect source precision or supply an SE");
        return new Row(chrom,pos,r.getRecordNumber(),variant,other,effect,beta,se);
    }

    static void run(Map<String,String> options, Path out, Map<String,Object> manifest, List<String> warnings) throws Exception {
        var input = PhmTables.input(options,"input");
        String format = FollowupSupport.required(options,"format");
        Layout layout = switch (format) {
            case "go2025" -> GO;
            case "boer2021" -> BOER;
            case "canonical" -> CANONICAL;
            default -> throw new IOException("Use --format go2025, boer2021 or canonical");
        };
        String build = FollowupSupport.required(options,"build");
        if (!Set.of("GRCh37","GRCh38").contains(build) || layout != CANONICAL && !build.equals("GRCh37"))
            throw new IOException("GO portal coordinates require GRCh37; canonical requires its actual GRCh37 or GRCh38 build");
        String method = options.getOrDefault("se-method",layout == GO ? "upstream-ci" : layout == BOER ? "beta-p" : "reported");
        String[] required = required(layout,method);
        boolean sort = PhmTables.flag(options,"sort",false);
        String invalid = options.getOrDefault("invalid","fail");
        if (!Set.of("fail","skip").contains(invalid)) throw new IOException("Use --invalid fail or skip");
        long retained = 0, rejected = 0, protective = 0;
        SortingCollection<Row> sorter = sort ? SortingCollection.newInstance(Row.class,new Codec(),ORDER,50000,out) : null;
        try (var table = PhmTables.open(input.path(),required);
             var output = VariantScoreAnalysis.output(out,"gwas.tsv","chrom","pos","variant","beta","se",
                     "other_allele","effect_allele","other_effect_id");
             var rejects = VariantScoreAnalysis.output(out,"rejected.tsv","input_row","source_variant","reason")) {
            Row previous = null;
            for (CSVRecord r : table) {
                Row row;
                try { row = convert(r,layout,method); }
                catch (IOException e) {
                    if (invalid.equals("fail")) throw new IOException("GWAS data row " + r.getRecordNumber() + ": " + e.getMessage(),e);
                    rejects.printRecord(r.getRecordNumber(),r.isSet(layout.variant()) ? r.get(layout.variant()) : "",e.getMessage());
                    rejected++;
                    continue;
                }
                if (sort) sorter.add(row);
                else {
                    if (previous != null && ORDER.compare(previous,row) > 0)
                        throw new IOException("Out-of-order GWAS data row " + row.source() + "; use --sort true or sort numerically by chromosome and position");
                    row.print(output);
                    previous = row;
                }
                retained++;
                if (row.beta() < 0) protective++;
            }
            if (retained == 0) throw new IOException("No valid GWAS data rows; check the declared format, build, allele and effect columns");
            if (sort) {
                sorter.doneAdding();
                try (var it = sorter.iterator()) { while (it.hasNext()) it.next().print(output); }
            }
        } finally { if (sorter != null) sorter.cleanup(); }
        input.check();
        manifest.put("input_sha256",input.sha256()); manifest.put("format",format);
        manifest.put("coordinate_build",build); manifest.put("sorted_on_request",sort);
        manifest.put("input_rows",retained + rejected); manifest.put("retained_rows",retained);
        manifest.put("rejected_rows",rejected); manifest.put("negative_effects",protective);
        manifest.put("se_method",method); manifest.put("effect_units",layout == CANONICAL ? "supplied beta units" : "log odds ratio per effect allele");
        manifest.put("allele_source",List.of(layout.other(),layout.effect()));
        if (method.equals("upstream-ci") && protective > 0)
            warnings.add("The source CI formula uses the absolute beta, including " + protective + " protective estimates. To compare a conventional 95% CI-width SE, select --se-method ci-width.");
        if (rejected > 0) warnings.add("See rejected.tsv for " + rejected + " omitted source rows.");
    }
}
