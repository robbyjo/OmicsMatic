/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import org.apache.commons.csv.CSVFormat;
import org.apache.commons.csv.CSVRecord;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.FollowupSupport.required;

/** Notebook h, cell 59. Keep roster order and check all scores before sex-specific masking. */
final class PrsCalibrationInput {
    static final List<String> TRAITS=List.of("asthma","ckd","coronary_heart_disease",
            "hypercholesterolemia","breast_cancer","prostate_cancer");
    private static final long MAX_BYTES=512L<<20;
    private static final int MAX_ROWS=1_000_000;
    private final Map<String,Pin> files=new LinkedHashMap<>();
    private final Map<String,Row> roster=new LinkedHashMap<>();
    final List<Row> kept=new ArrayList<>();
    boolean phenotypes;

    record Row(String id, int sex, double[] pcs, int missingPc, double[] raw, int[] cases) {
        boolean eligible(int index) { return index<4 || sex==index; }
    }

    private void checkSize(Path path) throws IOException {
        if (Files.size(path)>MAX_BYTES) throw new IOException("Use uncompressed input files up to 512 MiB each");
    }

    private static void checkCount(int count,long bytesPerRow) throws IOException {
        if (count>=MAX_ROWS || (count+1)*bytesPerRow>Runtime.getRuntime().maxMemory()/2)
            throw new IOException("Roster exceeds the memory budget or one million rows. Check IDs and available heap");
    }

    private static String key(CSVRecord r,String column) throws IOException {
        String id=field(r,column);
        if (id.equals("NA") || id.length()>256 || id.chars().anyMatch(c -> Character.isWhitespace(c) || Character.isISOControl(c)))
            throw new IOException("Check the sample key at record "+r.getRecordNumber()+". Supply a nonmissing identifier without whitespace");
        return id;
    }

    private static double numeric(CSVRecord r,String column) throws IOException {
        String s=r.get(column);
        if (s.equals("NA") || s.isEmpty()) return Double.NaN;
        if (s.length()<=64) {
            try {
                double v=Double.parseDouble(s);
                if (Double.isFinite(v)) return v;
            } catch (NumberFormatException ignored) {}
        }
        throw new IOException("Expected a finite number or NA in "+column+" at record "+r.getRecordNumber());
    }

    private static int phenotype(CSVRecord r,String name) throws IOException {
        return switch (r.get(name)) {
            case "", "NA" -> -1;
            case "0" -> 0;
            case "1" -> 1;
            default -> throw new IOException("Use 0, 1 or NA for "+name+" at record "+r.getRecordNumber());
        };
    }

    private void readRoster(Pin pin,boolean separate) throws IOException {
        checkSize(pin.path());
        List<String> names=new ArrayList<>(List.of("person_id","sex_at_birth"));
        for (int i=1;i<=15;i++) names.add("PC"+i);
        if (!separate) for (String t:TRAITS) names.add(t+"_pgs_uncalibrated");
        try (var table=open(pin.path(),names.toArray(String[]::new))) {
            var fields=table.getHeaderNames();
            if (separate && TRAITS.stream().anyMatch(t -> fields.contains(t+"_pgs_uncalibrated")))
                throw new IOException("Choose either --score-dir or wide raw scores in --input");
            long n=TRAITS.stream().filter(fields::contains).count();
            if (n!=0 && n!=TRAITS.size()) throw new IOException("Supply all six binary outcome columns or omit all six");
            phenotypes=n>0;
            for (var r:table) {
                checkCount(roster.size(),1600);
                String id=key(r,"person_id");
                int sex=switch(r.get("sex_at_birth")) { case "Female" -> 4; case "Male" -> 5; default -> -1; };
                double[] design=new double[10], raw=new double[6];
                int missing=0;
                for (int j=1;j<=15;j++) {
                    double v=numeric(r,"PC"+j);
                    if (Double.isNaN(v)) missing++;
                    if (j<=10) design[j-1]=v;
                }
                var cases=new int[6];
                for (int j=0;j<6;j++) {
                    String t=TRAITS.get(j);
                    raw[j]=separate ? Double.NaN : numeric(r,t+"_pgs_uncalibrated");
                    cases[j]=phenotypes ? phenotype(r,t) : -1;
                }
                if (roster.putIfAbsent(id,new Row(id,sex,design,missing,raw,cases))!=null)
                    throw new IOException("Duplicate person_id in roster at record "+r.getRecordNumber());
            }
        }
        if (roster.isEmpty()) throw new IOException("No rows in the cohort roster");
    }

    private void join(int index,Pin pin,List<String> warnings) throws IOException {
        checkSize(pin.path());
        var seen=new HashSet<String>();
        int extra=0;
        try (var table=open(pin.path(),CSVFormat.RFC4180,"s","sum_weights")) {
            for (var r:table) {
                checkCount(seen.size(),1000);
                String id=key(r,"s");
                if (!seen.add(id)) throw new IOException("Duplicate s in "+TRAITS.get(index)+" at record "+r.getRecordNumber());
                double v=numeric(r,"sum_weights");
                Row row=roster.get(id);
                if (row==null) extra++;
                else row.raw()[index]=v;
            }
        }
        if (extra>0) warnings.add(TRAITS.get(index)+": ignored "+extra+" scores outside the supplied roster.");
    }

    static PrsCalibrationInput read(Map<String,String> opts,Path dir,Map<String,Object> log,List<String> warnings)
            throws IOException {
        var cohort=new PrsCalibrationInput();
        var rosterPin=input(opts,"input");
        cohort.files.put("roster",rosterPin);
        boolean separate=opts.containsKey("score-dir");
        if (separate) {
            Path folder=Path.of(required(opts,"score-dir")).toAbsolutePath().normalize();
            for (String t:TRAITS) cohort.files.put(t,Pin.read(folder.resolve(t+"_scores.csv")));
        }
        cohort.readRoster(rosterPin,separate);
        if (separate) for (int j=0;j<6;j++) cohort.join(j,cohort.files.get(TRAITS.get(j)),warnings);
        int unknown=0;
        try (var excluded=VariantScoreAnalysis.output(dir,"exclusions.tsv","person_id","missing_pcs","missing_raw_scores")) {
            for (Row r:cohort.roster.values()) {
                var missing=new ArrayList<String>();
                for (int j=0;j<6;j++) if (Double.isNaN(r.raw()[j])) missing.add(TRAITS.get(j));
                if (r.missingPc()!=0 || !missing.isEmpty()) {
                    excluded.printRecord(r.id(),r.missingPc(),String.join(",",missing));
                    continue;
                }
                if (r.sex()<0) unknown++;
                cohort.kept.add(r);
            }
        }
        int n=cohort.roster.size(), dropped=n-cohort.kept.size();
        if (dropped>0) warnings.add("Excluded "+dropped+" of "+n+" rows before sex-specific masking. Check exclusions.tsv and join keys.");
        if (unknown>0) warnings.add(unknown+" retained rows lack an exact Female or Male sex_at_birth. Both sex-specific scores are masked.");
        if (cohort.kept.isEmpty()) throw new IOException("No complete rows. Check all six raw scores, PC1 through PC15 and exact IDs");
        log.put("input_rows",n);
        log.put("retained",cohort.kept.size());
        log.put("unrecognized_sex_at_birth",unknown);
        log.put("input_layout",separate ? "AoUPRS score CSVs" : "wide TSV");
        log.put("phenotypes",cohort.phenotypes);
        cohort.roster.clear();
        return cohort;
    }

    void verify(Map<String,Object> log) throws IOException {
        var hashes=new TreeMap<String,String>();
        for (var e:files.entrySet()) {
            Pin pin=e.getValue();
            pin.check();
            if (!FollowupSupport.hash(pin.path()).equals(pin.sha256()))
                throw new IOException("Input changed during calibration. Restore "+e.getKey());
            hashes.put(e.getKey(),pin.sha256());
        }
        log.put("input_sha256",hashes);
    }
}
