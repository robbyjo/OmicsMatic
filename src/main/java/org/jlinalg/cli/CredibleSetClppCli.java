/* Copyright (C) 2026 JLinAlg contributors
 * SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.IOException;
import java.io.PrintStream;
import java.math.BigDecimal;
import java.nio.file.Path;
import java.util.HashMap;
import java.util.Map;
import java.util.regex.Pattern;
import org.jlinalg.coloc.CredibleSetClpp;
import org.jlinalg.coloc.CredibleSetClpp.Memberships;
import org.jlinalg.coloc.CredibleSetClpp.Signal;
import org.jlinalg.coloc.CredibleSetClpp.Variant;

/** P181's allele-exact, credible-set-based xQTL and FinnGen calculation. */
final class CredibleSetClppCli {
    private CredibleSetClppCli() { }

    private static final Pattern XQTL_VARIANT = Pattern.compile("(.+)_([0-9]+)_([^_]+)_([^_]+)_b38");
    private static final String[] XQTL = {"tissue", "phenotype_id", "cs_id", "variant_id", "pip"};
    private static final String[] FINNGEN = {"trait", "region", "cs", "chromosome", "position", "allele1", "allele2", "cs_specific_prob"};
    private static final String HELP = """
            Usage: coloc-clpp --xqtl CREDIBLE_SETS.tsv[.gz] --finngen CREDIBLE_SETS.tsv[.gz]
            Supply GRCh38 SuSiE credible-set members. Select eligible FinnGen sets before running.
            xQTL columns: tissue, phenotype_id, cs_id, variant_id (chr_pos_ref_alt_b38), pip
            FinnGen columns: trait, region, cs, chromosome, position, allele1, allele2, cs_specific_prob
            Writes a TSV of all set pairs sharing an allele-exact variant to standard output.
            passes_clpp_0_01 is true only for CLPP > 0.01. Diagnostics go to standard error.
            """;

    static int run(String[] args, PrintStream output, PrintStream error) {
        if (args.length>0 && args[0].equals("metabolic"))
            return MetabolicClpp.run(java.util.Arrays.copyOfRange(args,1,args.length),output,error);
        if (args.length == 1 && args[0].equals("--help")) {
            output.print(HELP);
            output.print(MetabolicClpp.HELP);
            return 0;
        }
        try {
            Map<String, Path> inputs = new HashMap<>();
            for (int i = 0; i < args.length; i += 2) {
                String option = args[i];
                if (!(option.equals("--xqtl") || option.equals("--finngen")) || i + 1 >= args.length)
                    throw new IllegalArgumentException("Expected --xqtl FILE and --finngen FILE; see --help");
                if (inputs.putIfAbsent(option, Path.of(args[i + 1])) != null)
                    throw new IllegalArgumentException("Duplicate option " + option);
            }
            if (inputs.size() != 2)
                throw new IllegalArgumentException("Supply both --xqtl and --finngen; see --help");
            Memberships xqtl = read(inputs.get("--xqtl"), true, error);
            Memberships finngen = read(inputs.get("--finngen"), false, error);
            var rows = CredibleSetClpp.compare(xqtl, finngen);
            output.println("tissue\tphenotype_id\tqtl_cs_id\tfinngen_trait\tfinngen_region\tfinngen_cs\tcs_overlap\tclpp\tpasses_clpp_0_01");
            for (var row : rows) {
                var x = row.xqtl();
                var f = row.finngen();
                output.println(String.join("\t", x.dataset(), x.feature(), x.setId(), f.dataset(), f.feature(), f.setId(),
                        Long.toString(row.sharedVariants()), row.clpp().stripTrailingZeros().toString(),
                        Boolean.toString(row.passesStudyThreshold())));
            }
            if (rows.isEmpty())
                error.println("WARNING: No shared allele-exact variant. Check genome build, REF/ALT order and credible-set membership.");
            if (output.checkError()) throw new IOException("Unable to write the result stream");
            return 0;
        } catch (IOException | IllegalArgumentException | ArithmeticException e) {
            error.println("ERROR: " + e.getMessage());
            return 2;
        }
    }

    private static Memberships read(Path path, boolean isXqtl, PrintStream error) throws IOException {
        var memberships = new Memberships();
        long skipped = 0;
        try (BufferedReader reader = EnrichmentDatabase.reader(path)) {
            String first = reader.readLine();
            if (first == null) throw new IOException(path + ": missing TSV header");
            String[] header = first.replaceFirst("^\uFEFF", "").split("\t", -1);
            Map<String, Integer> columns = new HashMap<>();
            for (int i = 0; i < header.length; i++)
                if (columns.putIfAbsent(header[i], i) != null)
                    throw new IOException(path + ": duplicate header " + header[i]);
            String[] required = isXqtl ? XQTL : FINNGEN;
            int[] at = new int[required.length];
            for (int i = 0; i < required.length; i++) {
                Integer index = columns.get(required[i]);
                if (index == null) throw new IOException(path + ": missing column " + required[i]);
                at[i] = index;
            }
            long number = 1;
            for (String line; (line = reader.readLine()) != null;) {
                number++;
                String[] row = line.split("\t", -1);
                if (row.length != header.length) throw new IOException(path + ":" + number + ": wrong number of fields");
                try {
                    String id = row[at[2]];
                    if (!isXqtl) id = finnGenSetId(id);
                    if (id == null) {
                        skipped++;
                        continue;
                    }
                    var signal = new Signal(row[at[0]], row[at[1]], id);
                    var variant = isXqtl ? xqtlVariant(row[at[3]]) : new Variant(row[at[3]], Long.parseLong(row[at[4]]),
                            row[at[5]], row[at[6]]);
                    memberships.add(signal, variant, new BigDecimal(row[at[isXqtl ? 4 : 7]]));
                } catch (IllegalArgumentException e) {
                    throw new IOException(path + ":" + number + ": " + e.getMessage(), e);
                }
            }
        }
        if (skipped > 0) error.println("WARNING: Skipped " + skipped + " unassigned FinnGen rows (missing cs or cs = -1).");
        return memberships;
    }

    private static String finnGenSetId(String id) {
        if (id.isEmpty() || id.equals("NA") || id.equals("NaN")) return null;
        try {
            int number = new BigDecimal(id).intValueExact();
            if (number == -1) return null;
            if (number < 1) throw new NumberFormatException();
            return Integer.toString(number);
        } catch (ArithmeticException | NumberFormatException e) {
            throw new IllegalArgumentException("Expected a positive FinnGen credible-set number or -1: " + id, e);
        }
    }

    private static Variant xqtlVariant(String id) {
        var match = XQTL_VARIANT.matcher(id);
        if (!match.matches())
            throw new IllegalArgumentException("Expected GRCh38 xQTL variant chr_pos_ref_alt_b38: " + id);
        return new Variant(match.group(1), Long.parseLong(match.group(2)), match.group(3), match.group(4));
    }
}
