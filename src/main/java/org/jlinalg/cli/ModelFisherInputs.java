/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVFormat;
import org.jlinalg.genetics.PlinkBedDataset.Sample;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Align protein/run flags to BED samples without conflating genotype and protein missingness. */
final class ModelFisherInputs {
    private ModelFisherInputs() {}
    private record Id(String fid,String iid) {}
    record Trait(String name, String protein, long[] cases) {}
    record Design(List<Trait> traits, long[] eligible, long[] female, long[] founders, long[] male) {}

    static void set(long[] bits,int i) { bits[i>>>6] |= 1L << (i&63); }

    private static int count(long[] a) {
        int n = 0;
        for (long word : a) n += Long.bitCount(word);
        return n;
    }

    static Design read(List<Sample> samples, Path fam, Path flags, Path dir, List<String> warnings)
            throws IOException {
        int n = samples.size(), words = (n+63)/64;
        long[] founders = new long[words], eligible = new long[words], female = new long[words], male = new long[words];
        int unknown = 0;
        for (int i=0;i<n;i++) {
            Sample sample = samples.get(i);
            if (sample.founder()) set(founders,i);
            if (sample.sex()==1) set(male,i);
            if (sample.sex()==2) set(female,i);
            if (sample.sex()==0) unknown++;
        }
        if (unknown>0) warnings.add("WARNING. Excluded " + unknown + " samples of unknown sex from association. "
                + "Founder allele frequencies still use their calls. Review the FAM sex column.");
        List<Trait> traits = new ArrayList<>();
        try (var ledger = output(dir,"traits.tsv","trait","samples","cases","controls","status")) {
            if (flags == null) {
                long[] affected = new long[words];
                try (var in = Files.newBufferedReader(fam)) {
                    String line;
                    int i=0;
                    while ((line=in.readLine())!=null) {
                        if (line.isBlank()) continue;
                        String[] row = line.strip().split("\\s+");
                        Sample sample = samples.get(i);
                        if (row.length!=6 || !sample.familyId().equals(row[0]) || !sample.individualId().equals(row[1]))
                            throw new IOException("FAM identity changed at sample " + (i+1));
                        switch (row[5]) {
                            case "0","-9","NA" -> { }
                            case "1","2" -> {
                                if (sample.sex()!=0) {
                                    set(eligible,i);
                                    if (row[5].equals("2")) set(affected,i);
                                }
                            }
                            default -> throw new IOException("Use FAM phenotypes 1/2 or 0, -9, NA for missing");
                        }
                        i++;
                    }
                    if (i!=n) throw new IOException("FAM sample count changed");
                }
                int cases = count(affected), total = count(eligible);
                if (cases == 0 || cases == total) throw new IOException("Require both eligible cases and controls in FAM");
                ledger.printRecord("FAM",total,cases,total-cases,"TESTED");
                traits.add(new Trait("FAM","FAM",affected));
            } else {
                var index = new HashMap<Id,Integer>();
                for (int i=0;i<n;i++) {
                    Sample s = samples.get(i);
                    index.put(new Id(s.familyId(),s.individualId()),i);
                    if (s.sex()!=0) set(eligible,i);
                }
                int total = count(eligible);
                if (total == 0) throw new IOException("No samples with known sex. Review the FAM sex field");
                var fmt = CSVFormat.TDF.builder().setHeader().setSkipHeaderRecord(true)
                        .setIgnoreSurroundingSpaces(false).setIgnoreEmptyLines(false).get();
                try (var reader=FollowupSupport.textReader(flags); var table=fmt.parse(reader)) {
                    var cols = table.getHeaderNames();
                    if (cols.size()<3 || !cols.subList(0,2).equals(List.of("FID","IID"))
                            || new HashSet<>(cols).size()!=cols.size())
                        throw new IOException("Expected FID IID followed by unique PROTEIN|RUN columns");
                    if ((long)words*(cols.size()-2) > 32_000_000L)
                        throw new IOException("Missingness masks exceed 256 MB. Process complete proteins together");
                    var all = new ArrayList<Trait>();
                    for (String name : cols.subList(2,cols.size())) {
                        String[] pair = name.split("\\|",-1);
                        if (pair.length!=2 || pair[0].isBlank() || pair[1].isBlank()
                                || name.chars().anyMatch(Character::isISOControl))
                            throw new IOException("Expected PROTEIN|RUN. Preserve identifiers exactly");
                        all.add(new Trait(name,pair[0],new long[words]));
                    }
                    for (var row : table) {
                        if (!row.isConsistent()) throw new IOException("Wrong missingness column count at row " + row.getRecordNumber());
                        Integer i = index.remove(new Id(row.get(0),row.get(1)));
                        if (i==null) throw new IOException("Unmatched or duplicate FID/IID at row " + row.getRecordNumber());
                        for (int t=0;t<all.size();t++) {
                            switch (row.get(t+2)) {
                                case "0" -> { }
                                case "1" -> { if (samples.get(i).sex()!=0) set(all.get(t).cases,i); }
                                default -> throw new IOException("Protein flag must be 0 for detected or 1 for missing at row " + row.getRecordNumber());
                            }
                        }
                    }
                    if (!index.isEmpty()) throw new IOException("Missing flags for " + index.size() + " FAM samples");
                    for (Trait trait : all) {
                        int cases = count(trait.cases);
                        String status = cases*20L >= 19L*total ? "MISSING_AT_LEAST_95_PERCENT"
                                : cases == 0 ? "NO_MISSING_PROTEIN" : "TESTED";
                        ledger.printRecord(trait.name,total,cases,total-cases,status);
                        if (status.equals("TESTED")) traits.add(trait);
                    }
                    if (traits.size()!=all.size()) warnings.add("WARNING. Skipped " + (all.size()-traits.size())
                            + " constant or high-missingness traits. Check traits.tsv and the strict 95% threshold.");
                }
            }
        }
        if (traits.isEmpty()) throw new VariantScoreAnalysis.Unavailable(
                "No eligible protein runs. Supply at least one variable trait with less than 95% missingness");
        return new Design(traits,eligible,female,founders,male);
    }
}
