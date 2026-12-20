/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.*;

/** Resolve GWAS headers once. Never choose between competing effects or sample sizes. */
final class LdscMungeColumns {
    private static final Set<String> SIGNED = Set.of("BETA", "B", "LOG_ODDS", "OR", "EFFECT",
            "EFFECTS", "ZSCORE", "Z_SCORE", "GC_ZSCORE", "Z");
    final int id, a1, a2, p, effect, info, frequency, n, cases, controls;
    final double nullValue, constant;
    private final String[] names;
    private final Map<String,Integer> header = new LinkedHashMap<>();
    final Map<String,String> selected = new LinkedHashMap<>();

    LdscMungeColumns(String[] names, Map<String,String> opts) throws IOException {
        this.names = names;
        for (int i = 0; i < names.length; i++)
            if (header.put(clean(names[i]), i) != null)
                throw new IOException("Duplicate normalized column " + names[i]);
        id = choose("SNP", true, "SNP MARKERNAME SNPID RS RSID RS_NUMBER RS_NUMBERS");
        a1 = choose("A1", true, "A1 ALLELE1 ALLELE_1 EFFECT_ALLELE REFERENCE_ALLELE INC_ALLELE EA");
        a2 = choose("A2", true, "A2 ALLELE2 ALLELE_2 OTHER_ALLELE NON_EFFECT_ALLELE DEC_ALLELE NEA");
        p = choose("P", true, "P PVALUE P_VALUE PVAL P_VAL GC_PVALUE");
        info = choose("INFO", false, "INFO");
        frequency = choose("FRQ", false, "EAF FRQ MAF FRQ_U F_U");
        n = choose("N", false, "N WEIGHT");
        cases = choose("N_CAS", false, "NCASE CASES_N N_CASE N_CASES N_CAS");
        controls = choose("N_CON", false, "N_CONTROLS N_CON NCONTROL CONTROLS_N N_CONTROL");
        if ((cases < 0) != (controls < 0))
            throw new IOException("Supply both N_CAS and N_CON");
        if ((n >= 0 ? 1 : 0) + (cases >= 0 ? 1 : 0) + (opts.containsKey("N") ? 1 : 0) != 1)
            throw new IOException("Supply exactly one sample size source (N column, N_CAS and N_CON, or --N)");
        constant = opts.containsKey("N") ? positive(opts.get("N"), "--N") : 0;
        if (constant > 0 && opts.containsKey("n-min"))
            throw new IOException("--n-min requires per-variant sample sizes");
        for (String name : List.of("NSTUDY", "N_STUDY", "NSTUDIES", "N_STUDIES"))
            if (constant > 0 && header.containsKey(name))
                throw new IOException("NSTUDY filtering is unsupported. Prepare the sample size column explicitly");
        if (opts.containsKey("signed-sumstats")) {
            String[] sign = opts.get("signed-sumstats").split(",", -1);
            if (sign.length != 2 || !header.containsKey(clean(sign[0])))
                throw new IOException("Supply --signed-sumstats COLUMN,NULL with an existing column");
            effect = header.get(clean(sign[0]));
            if (selected.containsValue(names[effect]))
                throw new IOException("The signed statistic must have its own column");
            selected.put("effect", names[effect]);
            nullValue = finite(sign[1], "--signed-sumstats null");
        } else {
            effect = choose("effect", true, String.join(" ", SIGNED));
            nullValue = clean(names[effect]).equals("OR") ? 1 : 0;
        }
    }

    private int choose(String role, boolean required, String aliases) throws IOException {
        int found = -1;
        for (String alias : aliases.split(" ")) {
            Integer i = header.get(alias);
            if (i == null) continue;
            if (found >= 0)
                throw new IOException("Ambiguous " + role + " columns " + names[found] + " and " + names[i]
                        + (role.equals("effect") ? ". Select one with --signed-sumstats COLUMN,NULL" : ""));
            found = i;
        }
        if (found >= 0) selected.put(role, names[found]);
        else if (required) throw new IOException("Missing " + role + " column. Check ldsc-tools munge --help");
        return found;
    }

    private static String clean(String value) {
        return value.toUpperCase(Locale.ROOT).replace('.', '_').replace('-', '_');
    }

    boolean missing(String[] row) {
        return absent(row[id]) || absent(row[a1]) || absent(row[a2]) || absent(row[p]) || absent(row[effect])
                || (frequency >= 0 && absent(row[frequency])) || (n >= 0 && absent(row[n]))
                || (cases >= 0 && (absent(row[cases]) || absent(row[controls])));
    }

    static boolean absent(String s) {
        return switch (s) {
            case ".", "NA", "NaN", "nan", "N/A", "null", "NULL", "None", "<NA>", "#N/A" -> true;
            default -> false;
        };
    }

    static double finite(String value, String field) throws IOException {
        try {
            char end = value.isEmpty() ? ' ' : value.charAt(value.length() - 1);
            if ((end >= '0' && end <= '9' || end == '.') && value.indexOf('x') < 0 && value.indexOf('X') < 0) {
                double result = Double.parseDouble(value);
                if (Double.isFinite(result)) return result;
            }
        } catch (NumberFormatException ignored) {
            // Report the field and input position rather than a Java parser exception.
        }
        throw new IOException("Expected a finite decimal for " + field + ", found " + value);
    }

    static double positive(String s, String field) throws IOException {
        double value = finite(s, field);
        if (value <= 0) throw new IOException("Expected a positive value for " + field);
        return value;
    }
}
