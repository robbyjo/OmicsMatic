/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVFormat;
import org.apache.commons.csv.CSVRecord;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Within-ADC pair review from np_phewas v0.11. No genotype edits or identity inference. */
final class StudyAdcDuplicates {
    private StudyAdcDuplicates() {}

    private static final Set<String> MISSING = Set.of("", "-4", "999", "9999", "888");
    private record Pair(String a, String b, double piHat) { }
    private record Visit(String source, Integer birth, boolean form) { }
    private record Sample(String iid, double miss, Visit visit) { }

    static void run(Path path, Path dir, Map<String,String> opts, Map<String,Object> manifest,
                    List<String> warnings) throws IOException {
        String source = FollowupSupport.required(opts, "source");
        manifest.put("source", source);
        manifest.put("workflow", "np_phewas v0.11 code/prep/adc/01");
        if (source.equals("psam")) {
            if (opts.containsKey("missing") || opts.containsKey("uds") || opts.containsKey("mds"))
                throw new IOException("Supply only the post-review PSAM with --source psam. Run --source con separately");
            AdcPsamReview.run(path, dir, manifest, warnings);
            return;
        }
        if (!source.equals("con")) throw new IOException("Choose --source con or psam");
        var imiss = input(opts, "missing");
        var uds = input(opts, "uds");
        var mds = input(opts, "mds");
        manifest.put("missing_sha256", imiss.sha256());
        manifest.put("uds_sha256", uds.sha256());
        manifest.put("mds_sha256", mds.sha256());
        var ids = new LinkedHashSet<String>();
        var pairs = pairs(path, ids);
        var missing = missingness(imiss.path(), ids);
        var keys = new HashSet<String>();
        for (String iid : ids) keys.add(suffix(iid));
        var visits = new HashMap<String, Visit>();
        visits(uds.path(), true, keys, visits);
        visits(mds.path(), false, keys, visits);
        if (visits.size() != keys.size())
            throw new IOException("Incomplete visit join. Supply exactly one eligible UDS or MDS row per NACCID. "
                    + (keys.size() - visits.size()) + " labels lack a matching visit");
        if (ids.size() != 2 * pairs.size() || keys.size() != ids.size())
            warnings.add("WARNING. Repeated IID or NACCID. The script processes pairs separately and can list "
                    + "one sample more than once. Resolve each shared identity across all pairs before acting.");
        review(dir, pairs, missing, visits, manifest, warnings);
        imiss.check();
        uds.check();
        mds.check();
    }

    private static String identifier(String id) throws IOException {
        if (id.isEmpty() || id.equals("0") || id.equals("NA") || id.equals(".") ||
                id.chars().anyMatch(c -> c < 33 || c > 126 || c == '"'))
            throw new IOException("Use nonmissing, unquoted, printable ASCII identifiers for ADC joins");
        return id;
    }

    private static String suffix(String iid) throws IOException {
        String key = identifier(iid.substring(iid.lastIndexOf('_') + 1));
        if (MISSING.contains(key))
            throw new IOException("A candidate NACCID is an 01a missing code. Verify the original sample labels "
                    + "before joining UDS or MDS records");
        return key;
    }

    private static List<Pair> pairs(Path path, Set<String> ids) throws IOException {
        var pairs = new ArrayList<Pair>();
        var format = CSVFormat.TDF.builder().setIgnoreSurroundingSpaces(false)
                .setIgnoreEmptyLines(false).setQuote(null).get();
        try (var t = open(path, format, StudyKingCohorts.CON)) {
            for (var row : t) {
                if (!field(row,"FID1").equals("0") || !field(row,"FID2").equals("0"))
                    throw new IOException("Step 01a forces FID 0. Check family IDs before using the ADC workflow");
                String a = identifier(field(row,"ID1")), b = identifier(field(row,"ID2"));
                if (a.equals(b)) throw new IOException("Self-pair in KING report at row " + row.getRecordNumber());
                StudyKingCohorts.concordance(row);
                double n = Integer.parseInt(field(row,"N"));
                double score = (2.0 * Integer.parseInt(field(row,"N_IBS2")) + Integer.parseInt(field(row,"N_IBS1"))) / (2 * n);
                ids.add(a);
                ids.add(b);
                pairs.add(new Pair(a,b,score));
            }
        }
        if (pairs.isEmpty()) throw new IOException("No KING candidates. Skip step 01a and review the PSAM separately");
        return pairs;
    }

    private static Map<String,Double> missingness(Path file, Set<String> ids) throws IOException {
        var data = new HashMap<String,Double>();
        try (var in = FollowupSupport.textReader(file)) {
            String[] header = in.readLine().strip().split("[ \\t]+");
            List<String> names = List.of(header);
            if (names.size() != new HashSet<>(names).size() ||
                    !names.containsAll(List.of("FID","IID","N_MISS","N_GENO","F_MISS")))
                throw new IOException("Supply the original PLINK .imiss header with FID IID N_MISS N_GENO F_MISS");
            int line = 1;
            for (String s; (s = in.readLine()) != null;) {
                line++;
                var cells = s.strip().split("[ \\t]+");
                if (cells.length != names.size()) throw new IOException("Check .imiss fields at line " + line);
                String id = identifier(cells[names.indexOf("IID")]);
                if (!ids.contains(id)) continue;
                int n = positive(cells[names.indexOf("N_GENO")],"N_GENO");
                int missed = Integer.parseInt(cells[names.indexOf("N_MISS")]);
                double f = number(cells[names.indexOf("F_MISS")],"F_MISS");
                // PLINK 1.9 reports rounded proportions. Sort on the printed value, as fread does.
                double ratio = (double) missed / n;
                double tolerance = missed == 0 ? 0 : 0.500001 * Math.pow(10, Math.floor(Math.log10(ratio)) - 3);
                if (missed < 0 || missed > n || f < 0 || f > 1 || Math.abs(f - ratio) > tolerance)
                    throw new IOException("Check PLINK missing counts and F_MISS at line " + line);
                if (!cells[names.indexOf("FID")].equals("0") || data.putIfAbsent(id, f == 0 ? 0.0 : f) != null)
                    throw new IOException("Supply exactly one .imiss record with FID 0 per candidate IID");
            }
        }
        if (data.size() != ids.size()) throw new IOException("Incomplete IID join. Restore all KING samples in --missing");
        return data;
    }

    private static Integer code(CSVRecord row, String name) throws IOException {
        String s = row.get(name).strip();
        if (MISSING.contains(s)) return null;
        try {
            return Integer.valueOf(s);
        } catch (NumberFormatException ex) {
            throw new IOException("Supply integer codes in " + name + " at row " + row.getRecordNumber()
                    + ". Check the visit file and the 01a missing codes");
        }
    }

    private static void visits(Path file, boolean uds, Set<String> keys, Map<String,Visit> visits) throws IOException {
        String mo = uds ? "BIRTHMO" : "MDSBIRTHMO", yr = uds ? "BIRTHYR" : "MDSBIRTHYR";
        var columns = new ArrayList<>(List.of("NACCID", "NPFORMVER", mo, yr));
        if (uds) columns.addAll(List.of("NACCVNUM", "NACCAVST"));
        CSVFormat format;
        try (var reader = FollowupSupport.textReader(file)) {
            String line = reader.readLine();
            format = line != null && line.contains("\t") ? CSVFormat.TDF : CSVFormat.DEFAULT;
        }
        try (var table = open(file, format.builder().setIgnoreEmptyLines(false)
                .setIgnoreSurroundingSpaces(false).get(), columns.toArray(String[]::new))) {
            for (var row : table) {
                String key = identifier(field(row,"NACCID"));
                if (!keys.contains(key)) continue;
                if (uds) {
                    Integer visit = code(row,"NACCVNUM");
                    if (visit == null || !visit.equals(code(row,"NACCAVST"))) continue;
                }
                Integer month = code(row,mo), year = code(row,yr);
                if ((month != null && (month < 1 || month > 12)) || (year != null && (year < 1 || year > 9999)))
                    throw new IOException("Check birth codes at row " + row.getRecordNumber() + ". Use the documented 01a sentinels");
                Integer birth = month == null || year == null ? null : year + 10000 * month;
                boolean form = code(row,"NPFORMVER") != null;
                if (visits.putIfAbsent(key, new Visit(uds ? "UDS" : "MDS", birth, form)) != null)
                    throw new IOException("Multiple eligible visits for a NACCID. Resolve UDS and MDS overlaps "
                            + "before comparing dates. The released dcast can aggregate counts on repeated rows");
            }
        }
    }

    private static Sample sample(String iid, Map<String,Double> missing, Map<String,Visit> visits) throws IOException {
        return new Sample(iid, missing.get(iid), visits.get(suffix(iid)));
    }

    private static void review(Path dir, List<Pair> pairs, Map<String,Double> missing, Map<String,Visit> visits,
                               Map<String,Object> manifest, List<String> warnings) throws IOException {
        var mismatch = new ArrayList<String>();
        var repeatedForm = new ArrayList<String>();
        var firstNoForm = new ArrayList<String>();
        int ties = 0, unknown = 0, neither = 0;
        try (var trace = output(dir,"review.tsv","pair","pi_hat","rank","iid","naccid","source","f_miss",
                "has_npformver","birth_match","script_action","reason")) {
            int index = 0;
            for (var pair : pairs) {
                index++;
                Sample a = sample(pair.a,missing,visits), b = sample(pair.b,missing,visits);
                // merge by IID is sorted before the stable pair/F_MISS order.
                boolean tied = a.miss == b.miss;
                if (tied) ties++;
                if (a.miss > b.miss || (tied && a.iid.compareTo(b.iid) > 0)) {
                    Sample swap = a;
                    a = b;
                    b = swap;
                }
                boolean absent = a.visit.birth == null || b.visit.birth == null;
                boolean same = !absent && a.visit.birth.equals(b.visit.birth);
                if (absent) unknown++;
                if (same && !a.visit.form && !b.visit.form) neither++;
                int rank = 0;
                for (Sample s : List.of(a,b)) {
                    String reason = "UNLISTED";
                    if (!same) {
                        mismatch.add(s.iid);
                        reason = absent ? "BIRTH_UNKNOWN" : "BIRTH_DIFFERENT";
                    } else if (s == b && s.visit.form && a.visit.form) {
                        repeatedForm.add(s.iid);
                        reason = "SECOND_WITH_FORM";
                    } else if (!s.visit.form && (s == a || a.visit.form)) {
                        firstNoForm.add(s.iid);
                        reason = "FIRST_WITHOUT_FORM";
                    }
                    trace.printRecord(index, pair.piHat, ++rank, s.iid, suffix(s.iid), s.visit.source,
                            s.miss, s.visit.form, absent ? "UNKNOWN" : same ? "YES" : "NO",
                            reason.equals("UNLISTED") ? "UNLISTED" : "REMOVE", reason);
                }
            }
        }
        int count = mismatch.size() + repeatedForm.size() + firstNoForm.size();
        try (var writer = Files.newBufferedWriter(dir.resolve("script-01a.txt"))) {
            for (var block : List.of(mismatch, repeatedForm, firstNoForm))
                for (String id : block) writer.write("0 " + id + "\n");
        }
        manifest.put("pairs", pairs.size());
        manifest.put("script_rows", count);
        manifest.put("birth_unknown_pairs", unknown);
        manifest.put("neither_form_pairs_same_birth", neither);
        manifest.put("tied_pairs", ties);
        warnings.add("WARNING. Review script-01a.txt against review.tsv and the original sample roster before "
                + "any exclusion. The output preserves text IDs. Check numeric identifiers for R type conversion. "
                + "No samples were removed. Historical participant decisions remain unverified.");
        if (unknown > 0) warnings.add("WARNING. Missing birth information in " + unknown
                + " pairs. The script lists both records. Confirm dates before acting.");
        if (neither > 0) warnings.add("WARNING. Neither record has NPFORMVER in " + neither
                + " matching pairs. The script lists the first, lower-missingness or tie-first record. Verify this rule.");
        if (ties > 0) warnings.add("WARNING. Equal F_MISS in " + ties
                + " pairs. Check the ASCII IID order used to break ties.");
    }
}
