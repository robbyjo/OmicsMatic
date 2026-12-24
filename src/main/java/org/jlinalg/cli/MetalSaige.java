/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;

import static org.jlinalg.cli.MetalNative.decimal;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Binary SAIGE Step 2 summary statistics to independent-cohort STDERR pooling. */
final class MetalSaige {
    private MetalSaige() {}

    private static final Set<String> REQUIRED = Set.of("CHR","POS","MarkerID","Allele1","Allele2",
            "BETA","SE","AF_Allele2","p.value","N_case","N_ctrl");

    private record Locus(String id, String chromosome, int position, String alleles) {}
    private record Cohort(String ancestry, int cases, Path file) {}

    private static int count(String value, String field, int minimum) throws IOException {
        if (!value.isEmpty() && value.length() <= 10 && value.chars().allMatch(c -> c >= '0' && c <= '9')) {
            long n = Long.parseLong(value);
            if (n >= minimum && n <= Integer.MAX_VALUE) return (int)n;
        }
        throw new IOException("Check integer " + field + " (minimum " + minimum + ")");
    }

    private static boolean token(String s) {
        return !s.isBlank() && !s.equals(".") && !s.equals("-") && !s.equalsIgnoreCase("NA")
                && s.chars().allMatch(c -> c > 32 && c < 127 && c != '"');
    }

    private static List<Cohort> plan(Path path) throws IOException {
        var cohorts = new ArrayList<Cohort>();
        var ids = new HashSet<String>();
        try (var reader = FollowupSupport.textReader(path)) {
            if (!"ancestry\tcases\tfile".equals(reader.readLine()))
                throw new IOException("Use ancestry, cases and file in that order, separated by tabs");
            for (String line; (line = reader.readLine()) != null;) {
                String[] f = line.split("\t",-1);
                if (f.length != 3 || !f[0].matches("[A-Z][A-Z0-9_-]*") || !ids.add(f[0]) || f[2].isBlank())
                    throw new IOException("Check study row " + (cohorts.size()+2) + " and unique uppercase ancestry codes");
                cohorts.add(new Cohort(f[0],count(f[1],"phenotype cases",0),path.resolveSibling(f[2]).normalize()));
            }
        }
        return cohorts;
    }

    private static Map<String,Integer> header(String line) throws IOException {
        if (line == null) throw new IOException("Missing Step 2 header");
        var columns = new HashMap<String,Integer>();
        for (String name : line.split("\t",-1)) {
            if (name.isBlank() || !name.equals(name.strip()) || columns.put(name,columns.size()) != null)
                throw new IOException("Check for blank or duplicate Step 2 columns");
        }
        var missing = new TreeSet<>(REQUIRED);
        missing.removeAll(columns.keySet());
        if (!missing.isEmpty()) throw new IOException("Missing SAIGE columns " + missing);
        if (columns.containsKey("native_status") != columns.containsKey("native_reason"))
            throw new IOException("Keep both native_status and native_reason in audited results");
        return columns;
    }

    private record Fields(Map<String,Integer> columns, String[] values) {
        String get(String field) { return values[columns.get(field)]; }
        String exclusion() throws IOException {
            if (columns.containsKey("native_status")) {
                String status = get("native_status"), reason = get("native_reason");
                if ("unreportable".equals(status) && !reason.isBlank()) return "unreportable:" + reason;
                if (!"reportable".equals(status) || !reason.isEmpty())
                    throw new IOException("Unknown native_status or inconsistent native_reason");
            }
            double af = decimal(get("AF_Allele2"),"AF_Allele2");
            if (af < 0 || af > 1) throw new IOException("AF_Allele2 outside [0,1]");
            // Filter before any effect-allele swap. This is not a MAF filter.
            return af > 0.005 ? null : "AF_Allele2<=0.005";
        }

        long validate(int cases) throws IOException {
            int nc = count(get("N_case"),"N_case",1);
            if (nc > cases) throw new IOException("N_case exceeds the declared phenotype cases");
            long n = (long)nc + count(get("N_ctrl"),"N_ctrl",1);
            if (columns.containsKey("N") && decimal(get("N"),"N") != n)
                throw new IOException("N must equal N_case + N_ctrl");
            decimal(get("BETA"),"BETA");
            if (decimal(get("SE"),"SE") <= 0) throw new IOException("SE must be positive");
            // The original probability can be much smaller than a Java double.
            SaigeSingleAudit.probability(get("p.value"));
            return n;
        }
    }

    private static long prepare(Cohort study, Path prepared, Map<String,Locus> loci,
                                VariantScoreAnalysis.TableWriter exclusions, long[] omitted) throws IOException {
        var seen = new HashSet<String>();
        long accepted = 0, lineNumber = 1;
        try (var reader = FollowupSupport.textReader(study.file());
             var writer = Files.newBufferedWriter(prepared)) {
            writer.write(MetalNative.INPUT + "\n");
            var columns = header(reader.readLine());
            for (String line; (line = reader.readLine()) != null;) {
                lineNumber++;
                var f = new Fields(columns,line.split("\t",-1));
                if (f.values.length != columns.size()) throw new IOException("Inconsistent row width");
                String id = f.get("MarkerID"), key = id.toUpperCase(Locale.ROOT);
                if (!token(id) || !seen.add(key)) throw new IOException("Missing, invalid or repeated MarkerID " + id);
                String reason = f.exclusion();
                if (reason != null) {
                    exclusions.printRecord(study.ancestry(),lineNumber,id,reason);
                    omitted[reason.startsWith("unreportable:") ? 1 : 0]++;
                    continue;
                }
                String a = f.get("Allele2"), b = f.get("Allele1");
                MetalNative.orientation(a,b,"+");
                String chromosome = f.get("CHR");
                if (!token(chromosome)) throw new IOException("Supply CHR for " + id);
                String bases = (a+b).toUpperCase(Locale.ROOT);
                String sorted = bases.charAt(0) < bases.charAt(1) ? bases : new StringBuilder(bases).reverse().toString();
                int position = count(f.get("POS"),"POS",1);
                if (!Integer.toString(position).equals(f.get("POS"))) throw new IOException("Use canonical POS for " + id);
                var locus = new Locus(id,chromosome,position,sorted);
                Locus previous = loci.putIfAbsent(key,locus);
                if (previous != null && !previous.equals(locus))
                    throw new IOException("Inconsistent MarkerID spelling, CHR, POS or forward alleles for " + id);
                long n = f.validate(study.cases());
                writer.write(String.join("\t",id,a,b,f.get("BETA"),"-",Long.toString(n),
                        f.get("SE"),f.get("AF_Allele2"),"+") + "\n");
                accepted++;
            }
            if (accepted == 0) throw new IOException("No eligible markers. Check the audit and frequency filter");
        } catch (IOException e) {
            throw new IOException(study.ancestry() + " line " + lineNumber + ". " + e.getMessage(),e);
        }
        return accepted;
    }

    static Map<String,String> prepare(Map<String,String> options, Path dir, Map<String,Object> meta,
                                      List<String> warnings) throws IOException {
        if (!"p191".equals(options.get("saige"))) throw new IOException("Use --saige p191");
        var manifest = PhmTables.input(options,"studies");
        var included = new ArrayList<Impute5Original.Pin>();
        var loci = new LinkedHashMap<String,Locus>();
        var pool = new LinkedHashMap<String,String>();
        pool.put("scheme","stderr");
        long[] omitted = new long[2];
        int excluded = 0;
        try (var studies = output(dir,"studies.tsv","ancestry","cases","status","index","rows","source_sha256");
             var exclusions = output(dir,"excluded.tsv","ancestry","line","MarkerID","reason")) {
            for (var cohort : plan(manifest.path())) {
                String code = cohort.ancestry();
                if (cohort.cases() < 20 || code.contains("OTH") || code.contains("MID")) {
                    studies.printRecord(code,cohort.cases(),cohort.cases()<20 ? "below-20" : "excluded-code","-",0,"-");
                    excluded++;
                    continue;
                }
                if (cohort.file().getFileName().toString().equals("-"))
                    throw new IOException("Specify an eligible study file for " + code);
                var source = Impute5Original.Pin.read(cohort.file());
                for (var prior : included)
                    if (Files.isSameFile(source.path(),prior.path()))
                        throw new IOException("Repeated cohort input " + code);
                included.add(source);
                int index = included.size();
                Path prepared = dir.resolve("study-" + index + ".tsv");
                long rows = prepare(cohort,prepared,loci,exclusions,omitted);
                source.check();
                studies.printRecord(code,cohort.cases(),"included",index,rows,source.sha256());
                pool.put("study"+index,prepared.toString());
            }
        }
        manifest.check();
        if (included.isEmpty()) throw new IOException("No eligible ancestry. Check phenotype counts and codes");
        try (var positions = output(dir,"positions.tsv","MarkerID","CHR","POS")) {
            for (var locus : loci.values()) positions.printRecord(locus.id(),locus.chromosome(),locus.position());
        }
        meta.put("profile","p191");
        meta.put("manifest_sha256",manifest.sha256());
        meta.put("ancestries_excluded",excluded);
        meta.put("frequency_exclusions",omitted[0]);
        meta.put("unreportable_exclusions",omitted[1]);
        warnings.add("P191. Verify independent cohorts, one phenotype and adjustment model, common assembly and forward alleles. "
                + "Check upstream SAIGE MAC and Firth settings. Pooling uses 1/SE². DeclaredN sums cases and controls.");
        warnings.add("Review studies.tsv and excluded.tsv. Excluded " + excluded + " ancestries, " + omitted[0]
                + " rows with AF_Allele2 <= 0.005 and " + omitted[1] + " unreportable rows.");
        if (included.size() == 1) warnings.add("Only one ancestry contributed. No between-study evidence is available.");
        return pool;
    }
}
