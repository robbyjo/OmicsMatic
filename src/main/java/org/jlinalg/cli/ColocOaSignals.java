/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardOpenOption;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.regex.Pattern;

/** Cross-check the OA side of each R035 plasma report against its ST3 signal. */
final class ColocOaSignals {
    private ColocOaSignals() {}

    private static final int LAST = 965;
    private static final Set<String> PHENOTYPES = Set.of("ALLOA","HIP","KNEE","THR","HIPKNEE","TJR",
            "TKR","HAND","FINGER","THUMB","SPINE");
    private static final Pattern VARIANT = Pattern.compile("(?:[1-9]|1[0-9]|2[0-2]):[1-9][0-9]*_([ACGT]+)_([ACGT]+)");
    private static final Pattern POSITIVE = Pattern.compile("[1-9][0-9]*");
    private static final Pattern RSID = Pattern.compile("rs[1-9][0-9]*");
    private static final Map<Integer,String> HEADER = Map.of(0,"Signal Identifier",1,"Loci",2," Signal within loci",
            3,"Osteoarthritis phenotype",4,"Variant",10,"rsid",11,"EA",12,"NEA");
    private static final String COLUMNS = "ROW\tPROTEIN\tSIGNAL\tST3_ROW\tST3_SIGNAL\tPHENOTYPE\tST3_PHENOTYPE"
            + "\tLOCUS\tST3_LOCUS\tOA_SNP\tST3_RSID\tOA_ALLELES\tST3_ALLELES\tORIENTATION\tCAVEAT\n";

    private record Signal(int row, String id, String phenotype, String locus, String marker, String ea, String nea) {}

    private final Map<String,Signal> index = new HashMap<>();
    private int next = 3;

    private void collect(int row, List<String> cells) throws IOException {
        if (row < 3) return;
        if (row > LAST) {
            if (cells.stream().allMatch(String::isEmpty)) return;
            if (row == 967 && cells.get(0).startsWith("Table headers are: Signal Identifier")
                    && cells.stream().skip(1).allMatch(String::isEmpty)) return;
            throw new IOException("Unexpected ST3 data at row " + row);
        }
        if (row != next || cells.size() < 13)
            throw new IOException("Expected ST3 row " + next + " with columns A through M");
        next++;
        if (row == 3) {
            for (var h : HEADER.entrySet())
                if (!cells.get(h.getKey()).equals(h.getValue()))
                    throw new IOException("Expected original ST3 header " + h.getValue());
            return;
        }
        String id = cells.get(0), locus = cells.get(1), number = cells.get(2), phenotype = cells.get(3);
        String variant = cells.get(4), marker = cells.get(10), ea = cells.get(11), nea = cells.get(12);
        var parts = VARIANT.matcher(variant);
        // Some ST3 rsid fields contain the complete variant key. Its allele order is not necessarily EA/NEA.
        if (!POSITIVE.matcher(locus).matches() || !POSITIVE.matcher(number).matches()
                || !PHENOTYPES.contains(phenotype) || !parts.matches()
                || !id.equals("Signal"+locus+"."+number+"_"+phenotype+"_"+variant)
                || (!RSID.matcher(marker).matches() && !marker.equals(variant))
                || ea.equals(nea) || !((ea.equals(parts.group(1)) && nea.equals(parts.group(2)))
                        || (ea.equals(parts.group(2)) && nea.equals(parts.group(1)))))
            throw new IOException("Inconsistent ST3 signal, phenotype, marker or alleles at row " + row);
        if (index.putIfAbsent(id,new Signal(row,id,phenotype,locus,marker,ea,nea)) != null)
            throw new IOException("Duplicate ST3 signal at row " + row + " for " + id);
    }

    static void write(DeepRipeWorkbook book, Path dir, Map<String,Object> manifest,
                      List<String> warnings) throws IOException {
        var signals = new ColocOaSignals();
        book.rows("ST3",signals::collect);
        if (signals.next != LAST+1) throw new IOException("Incomplete ST3. Restore the original R035 workbook");
        var table = new StringBuilder(COLUMNS);
        var linked = new HashSet<String>();
        var seen = new HashSet<Integer>();
        var swapped = new ArrayList<Integer>();
        var mismatches = new ArrayList<Integer>();
        // ColocOaPlasma emits a plain TSV with no embedded control characters.
        // Preserve identifier bytes, including any unexpected spaces, for the exact match.
        try (var input = Files.newBufferedReader(dir.resolve("source.tsv"))) {
            String header = input.readLine();
            String[] names = header == null ? new String[0] : header.split("\t",-1);
            if (names.length != 22 || !names[0].equals("ROW") || !names[1].equals("PHENOTYPE")
                    || !names[2].equals("LOCUS") || !names[3].equals("OA_SNP") || !names[5].equals("OA_ALLELES")
                    || !names[10].equals("PROTEIN") || !names[21].equals("SIGNAL"))
                throw new IOException("Expected the ST28 source.tsv column order");
            for (String line; (line = input.readLine()) != null;) {
                String[] report = line.split("\t",-1);
                if (report.length != 22) throw new IOException("Expected 22 ST28 source.tsv fields");
                int row = AnalysisFileSupport.positive(report[0],"ST28 ROW");
                if (row < 5 || row > 24 || !seen.add(row))
                    throw new IOException("Unexpected or duplicate ST28 row " + row);
                String id = report[21];
                // Remove only the extra period immediately after Signal, and only for lookup.
                Signal s = id.startsWith("Signal.") ? signals.index.get("Signal"+id.substring("Signal.".length())) : null;
                if (s == null) throw new IOException("No matching ST3 signal at ST28 row " + row + " for " + id);
                String phenotype = report[1], locus = report[2], marker = report[3];
                String alleles = report[5], protein = report[10];
                if (!s.phenotype.equals(phenotype) || !s.locus.equals(locus) || !s.marker.equals(marker))
                    throw new IOException("Phenotype, locus or OA marker differs between ST28 row " + row + " and ST3 row " + s.row);
                if (!alleles.matches("[ACGT]+/[ACGT]+") || protein.isBlank() || protein.codePoints().anyMatch(Character::isISOControl))
                    throw new IOException("Invalid OA allele pair or protein at ST28 row " + row);
                linked.add(s.id);
                String pair = s.ea+"/"+s.nea;
                String orientation, caveat;
                if (alleles.equals(pair)) {
                    orientation = "SAME";
                    caveat = "Same printed EA/NEA order. Strand and build untested.";
                } else if (alleles.equals(s.nea+"/"+s.ea)) {
                    swapped.add(row);
                    orientation = "SWAPPED";
                    caveat = "Reversed printed EA/NEA order. Effects retained as reported.";
                } else {
                    mismatches.add(row);
                    orientation = "MISMATCH";
                    caveat = "Check marker and allele definitions before comparing effects.";
                }
                table.append(String.join("\t",Integer.toString(row),protein,id,Integer.toString(s.row),s.id,
                        phenotype,s.phenotype,locus,s.locus,marker,s.marker,alleles,pair,orientation,caveat)).append('\n');
            }
        }
        if (seen.isEmpty()) throw new IOException("No ST28 reports to link to ST3");
        Files.writeString(dir.resolve("signal-links.tsv"),table,StandardOpenOption.CREATE_NEW);
        manifest.put("st3_rows",signals.index.size());
        manifest.put("signal_links",seen.size());
        manifest.put("distinct_signals",linked.size());
        manifest.put("signal_same",seen.size()-swapped.size()-mismatches.size());
        manifest.put("signal_swapped",swapped.size());
        manifest.put("signal_mismatch",mismatches.size());
        manifest.put("signal_swapped_rows",swapped);
        manifest.put("signal_mismatch_rows",mismatches);
        if (!swapped.isEmpty()) warnings.add("WARNING. ST28 rows " + swapped + " reverse the printed ST3 OA allele order. "
                + "Check each protein in signal-links.tsv before interpreting directions. Effects are unchanged.");
        if (!mismatches.isEmpty()) warnings.add("WARNING. ST28 rows " + mismatches + " have different OA alleles from ST3. "
                + "Check signal-links.tsv and resolve the original marker definitions before comparing effects.");
    }
}
