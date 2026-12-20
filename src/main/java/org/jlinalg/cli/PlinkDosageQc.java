/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.math.BigDecimal;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardOpenOption;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.regex.Pattern;

/** P107 summary-statistic screen for one case-control cohort and stratum. */
final class PlinkDosageQc {
    private PlinkDosageQc() {}

    private static final List<String> REQUIRED = List.of("ID","BETA","SE","P","MAF","INFO");
    private static final Pattern DECIMAL = Pattern.compile("[+-]?(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[eE][+-]?[0-9]+)?");
    private static final BigDecimal HALF = new BigDecimal("0.5");
    private static final BigDecimal MIN_INFO = new BigDecimal("0.3");
    private static final BigDecimal FIVE = BigDecimal.valueOf(5);

    static void run(Path summary, Path dir, int cases, int controls,
                    Map<String,Object> manifest, List<String> warnings) throws IOException {
        if (cases <= 0 || controls <= 0)
            throw new IOException("Supply positive case and control counts for this cohort and stratum");
        BigDecimal multiplier = BigDecimal.valueOf(2L * Math.min(cases,controls));
        var ids = new HashSet<String>();
        int passed = 0;
        try (var in = FollowupSupport.textReader(summary)) {
            String header = in.readLine();
            Map<String,Integer> index = columns(header);
            var create = StandardOpenOption.CREATE_NEW;
            try (var qualified = Files.newBufferedWriter(dir.resolve("qualified.tsv"),create);
                 var ledger = Files.newBufferedWriter(dir.resolve("cohort-qc.tsv"),create)) {
                qualified.write(header + "\n");
                ledger.write("ID\tEFFECTIVE_COUNT\tSTATUS\n");
                for (String line; (line = in.readLine()) != null;) {
                    int lineNo = ids.size()+2;
                    String[] row = line.split("\t",-1);
                    if (row.length != index.size() || line.indexOf('\ufffd') >= 0)
                        throw new IOException("Invalid summary width or encoding at line " + lineNo);
                    String id = row[index.get("ID")];
                    if (id.isEmpty() || id.equals(".") || id.equals("NA")
                            || id.codePoints().anyMatch(c -> Character.isWhitespace(c)
                                    || Character.isSpaceChar(c) || Character.isISOControl(c)))
                        throw new IOException("Missing or invalid ID at summary line " + lineNo);
                    if (!ids.add(id)) throw new IOException("Duplicate ID at summary line " + lineNo);

                    var reasons = new ArrayList<String>();
                    BigDecimal beta = statistic(row,index,"BETA",lineNo,reasons);
                    statistic(row,index,"SE",lineNo,reasons);
                    statistic(row,index,"P",lineNo,reasons);
                    BigDecimal maf = statistic(row,index,"MAF",lineNo,reasons);
                    BigDecimal info = statistic(row,index,"INFO",lineNo,reasons);
                    if (beta != null && beta.abs().compareTo(FIVE) > 0) reasons.add("ABS_BETA_GT_5");
                    if (info != null && info.compareTo(MIN_INFO) < 0) reasons.add("INFO_LT_0.3");
                    String effective = ".";
                    if (maf != null && info != null) {
                        // Preserve decimal equality even when binary floating point rounds a product across 5.
                        BigDecimal count = multiplier.multiply(maf).multiply(info).stripTrailingZeros();
                        effective = count.scale() > 128 ? count.toString() : count.toPlainString();
                        if (count.compareTo(FIVE) <= 0) reasons.add("EFFECTIVE_COUNT_LE_5");
                    }
                    if (reasons.isEmpty()) {
                        qualified.write(line + "\n");
                        passed++;
                    }
                    ledger.write(id + "\t" + effective + "\t"
                            + (reasons.isEmpty() ? "PASS" : String.join(",",reasons)) + "\n");
                }
                if (ids.isEmpty()) throw new IOException("Supply at least one summary row for this cohort and stratum");
            }
        } catch (ArithmeticException ex) {
            throw new IOException("Summary decimal exponent exceeds the supported range",ex);
        }
        manifest.put("cases",cases);
        manifest.put("controls",controls);
        manifest.put("examined",ids.size());
        manifest.put("passed",passed);
        manifest.put("excluded",ids.size()-passed);
        if (passed < ids.size())
            warnings.add("WARNING. Excluded " + (ids.size()-passed) + " of " + ids.size()
                    + " variants. Inspect cohort-qc.tsv and confirm the case and control counts for this stratum."
                    + (passed == 0 ? " No variants passed. Do not pool the empty table." : ""));
    }

    private static Map<String,Integer> columns(String header) throws IOException {
        if (header == null || header.indexOf('\ufffd') >= 0) throw new IOException("Missing or invalid summary header");
        var index = new HashMap<String,Integer>();
        String[] fields = header.split("\t",-1);
        for (int i = 0; i < fields.length; i++)
            if (fields[i].isBlank() || index.put(fields[i],i) != null)
                throw new IOException("Require unique nonblank summary column names");
        for (String key : REQUIRED) if (!index.containsKey(key)) throw new IOException("Missing summary column " + key);
        return index;
    }

    private static BigDecimal statistic(String[] row, Map<String,Integer> index, String key,
                                        int lineNo, List<String> reasons) throws IOException {
        String token = row[index.get(key)];
        if (token.equals("NA") || token.equals(".")) {
            reasons.add("MISSING_" + key);
            return null;
        }
        BigDecimal x;
        try {
            if (!DECIMAL.matcher(token).matches()) throw new NumberFormatException();
            x = new BigDecimal(token);
        } catch (NumberFormatException ex) {
            throw new IOException("Expected a decimal, NA or . for " + key + " at summary line " + lineNo,ex);
        }
        boolean ok = switch (key) {
            case "SE" -> x.signum() > 0;
            case "P","INFO" -> x.signum() >= 0 && x.compareTo(BigDecimal.ONE) <= 0;
            case "MAF" -> x.signum() >= 0 && x.compareTo(HALF) <= 0;
            default -> true;
        };
        if (!ok) throw new IOException("Out-of-range " + key + " at summary line " + lineNo);
        return x;
    }
}
