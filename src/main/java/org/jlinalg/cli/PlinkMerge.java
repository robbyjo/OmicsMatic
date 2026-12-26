/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.cli.AnalysisFileSupport.Pin;
import org.jlinalg.cli.VariantScoreAnalysis.TableWriter;
import org.jlinalg.genetics.PlinkBedDataset;
import static org.jlinalg.cli.FollowupSupport.required;

/** Two autosomal BED panels. Sample order is PLINK --indiv-sort 0, with --keep-allele-order. */
final class PlinkMerge {
    private PlinkMerge() {}
    static final Set<String> ALLOWED = Set.of("task","engine","options-file","bfile","bmerge",
            "genome-build","merge-mode","markers","out");
    static final String HELP = """
            plink-tools --task merge --bfile FIRST --bmerge SECOND --genome-build GRCh37|GRCh38 --out NEW
              Java, two variant-major autosomal BED/BIM/FAM trios on one assembly and strand.
              --markers union (default) or shared. Match unique variant IDs and verify coordinates.
              --merge-mode 1 (default) ignores missing calls and blanks nonmissing disagreements.
                2 fills missing first calls. 3 prefers nonmissing second calls.
                4 keeps first calls. 5 takes second calls, including missing.
                6 reports all disagreements. 7 reports only nonmissing disagreements.
              Modes 1-5 write merged.bed/.bim/.fam. Modes 6-7 write differences.tsv only plus audits.
              Match both FID and IID. Preserve first-panel alleles and append new samples.
              Review merge.tsv, markers.tsv and WARNINGS.md before downstream analysis.
              Keep all outputs private. See docs/literature/plink-merge.md.
            """;

    static int run(PlinkToolsCli.Parsed parsed, PrintStream out, PrintStream err) {
        var opts = parsed.options();
        return VariantScoreAnalysis.execute("plink-tools","merge",opts,out,err,(dir,meta,warnings) -> {
            PlinkToolsCli.validateOptions(opts, ALLOWED);
            if (!"native".equals(opts.getOrDefault("engine","native"))) throw new IOException("Use --engine native");
            String build = required(opts,"genome-build");
            if (!Set.of("GRCh37","GRCh38").contains(build)) throw new IOException("Specify GRCh37 or GRCh38");
            String requested = opts.getOrDefault("merge-mode","1");
            String markers = opts.getOrDefault("markers","union");
            if (!requested.matches("[1-7]")) throw new IOException("Select a merge mode from 1 to 7");
            if (!Set.of("shared","union").contains(markers)) throw new IOException("Choose --markers shared or union");
            int mode = Integer.parseInt(requested);
            if (mode >= 6 && opts.containsKey("markers"))
                throw new IOException("Omit --markers in comparison modes. Only shared sites and samples are compared");
            meta.put("engine","native");
            meta.put("genome_build",build);
            meta.put("merge_mode",mode);
            meta.put("markers",mode >= 6 ? "shared" : markers);
            if (parsed.recipeSha256() != null) meta.put("options_file_sha256",parsed.recipeSha256());
            var pins = new LinkedHashMap<String,Pin>();
            var hashes = new LinkedHashMap<String,String>();
            for (String input : List.of("bfile","bmerge")) {
                Path prefix = Path.of(required(opts,input)).toAbsolutePath().normalize();
                for (String ext : List.of("fam","bim","bed")) {
                    var pin = Pin.read(Path.of(prefix+"."+ext));
                    pins.put(input+"."+ext,pin);
                    hashes.put(input+"."+ext,pin.sha256());
                }
            }
            meta.put("input_sha256", hashes);
            try (var first = PlinkBedDataset.open(Path.of(opts.get("bfile")), Set.of());
                 var second = PlinkBedDataset.open(Path.of(opts.get("bmerge")), Set.of())) {
                var stats = new LinkedHashMap<String,Long>();
                var roster = samples(first, second, pins, dir, mode, stats, warnings);
                var sites = markers(first, second, pins, stats, warnings);
                process(first, second, roster, sites, dir, mode, markers.equals("shared"), stats, warnings);
                for (var pin : pins.values()) pin.check();
                try (var report = VariantScoreAnalysis.output(dir,"merge.tsv","measure","count")) {
                    for (var entry : stats.entrySet()) report.printRecord(entry.getKey(), entry.getValue());
                }
                meta.put("merge", stats);
            }
            warnings.add("Keep genotypes, identities and reports private. Confirm assembly, strand and sample IDs. "
                    + "Review markers.tsv and merge.tsv before analysis. No strand flips or ancestry checks were inferred.");
        });
    }

    private record Key(String fid, String iid) {}
    private record Roster(int[] second, int shared) {}

    private static Roster samples(PlinkBedDataset a, PlinkBedDataset b, Map<String,Pin> pins, Path dir,
                                  int mode, Map<String,Long> stats, List<String> warnings) throws IOException {
        var index = new LinkedHashMap<Key,Integer>();
        var records = new ArrayList<String>();
        int[] second = new int[a.samples().size() + b.samples().size()];
        Arrays.fill(second, -1);
        int shared = 0, changed = 0;
        for (String name : List.of("bfile","bmerge")) {
            boolean incoming = name.equals("bmerge");
            var samples = (incoming ? b : a).samples();
            int row = 0;
            try (var in = Files.newBufferedReader(pins.get(name+".fam").path())) {
                for (String line; (line = in.readLine()) != null;) {
                    if (line.isBlank()) continue;
                    String[] f = fields(line);
                    var person = samples.get(row);
                    if (!f[0].equals(person.familyId()) || !f[1].equals(person.individualId()))
                        throw new IOException("FAM sample order changed");
                    var key = new Key(f[0], f[1]);
                    String record = String.join("\t", f);
                    Integer i = index.putIfAbsent(key, records.size());
                    if (i == null) {
                        i = records.size();
                        records.add(record);
                    } else {
                        shared++;
                        if (!record.equals(records.get(i))) changed++;
                    }
                    if (incoming) second[i] = row;
                    row++;
                }
            }
            if (row != samples.size()) throw new IOException("FAM sample count changed");
        }
        if (mode <= 5) {
            try (var fam = Files.newBufferedWriter(dir.resolve("merged.fam"))) {
                for (String record : records) {
                    fam.write(record);
                    fam.write('\n');
                }
            }
        }
        stats.put("samples_first",(long)a.samples().size());
        stats.put("samples_second",(long)b.samples().size());
        stats.put("samples_shared",(long)shared);
        stats.put("samples_union",(long)records.size());
        stats.put("different_fam_records",(long)changed);
        if (changed > 0) warnings.add("WARNING. " + changed + " shared samples have different FAM metadata. "
                + "Check pedigree, sex and phenotype fields. Merges retain the first record.");
        return new Roster(Arrays.copyOf(second, records.size()), shared);
    }

    private static String[] fields(String line) throws IOException {
        String[] f = line.strip().split("[ \\t]+");
        if (f.length != 6) throw new IOException("Expected six metadata fields per line");
        return f;
    }

    private static final class Site {
        final int chrom, bp;
        final String name, cm, a1, a2;
        long first = -1, second = -1;
        boolean swap;

        Site(String[] f) throws IOException {
            chrom = Integer.parseInt(f[0]);
            name = f[1];
            cm = f[2];
            bp = Integer.parseInt(f[3]);
            a1 = f[4];
            a2 = f[5];
            if (chrom < 1 || chrom > 22 || bp < 1 || !Integer.toString(chrom).equals(f[0]))
                throw new IOException("Use numeric autosomes 1-22 and positive base-pair coordinates");
            if (name.equals(".") || !valid(a1) || !valid(a2) || a1.equalsIgnoreCase(a2))
                throw new IOException("Use unique marker IDs and two distinct, resolved alleles per variant");
        }

        private static boolean valid(String allele) {
            return !allele.equals("0") && !allele.equals(".") && !allele.contains("/");
        }
        boolean shared() { return first >= 0 && second >= 0; }
        String call(int code) {
            return switch (code) {
                case 0 -> a1+"/"+a1;
                case 1 -> "0/0";
                case 2 -> a1+"/"+a2;
                case 3 -> a2+"/"+a2;
                default -> throw new IllegalArgumentException("Unexpected BED code");
            };
        }
    }

    private static List<Site> markers(PlinkBedDataset first, PlinkBedDataset second, Map<String,Pin> pins,
                                      Map<String,Long> stats, List<String> warnings) throws IOException {
        var byId = new HashMap<String,Site>();
        var sorted = new ArrayList<Site>();
        long shared = 0, swaps = 0, cmChanges = 0, tied = 0, retained = 0;
        for (String name : List.of("bfile","bmerge")) {
            boolean incoming = name.equals("bmerge");
            long row = 0;
            try (var in = Files.newBufferedReader(pins.get(name+".bim").path())) {
                for (String line; (line = in.readLine()) != null;) {
                    if (line.isBlank()) continue;
                    Site candidate = new Site(fields(line));
                    Site site = byId.putIfAbsent(candidate.name, candidate);
                    if (site == null) {
                        retained += 384L + 2L * line.length();
                        if (retained > Runtime.getRuntime().maxMemory() / 2)
                            throw new IOException("Insufficient heap for the BIM union. Increase -Xmx or split by chromosome");
                        sorted.add(candidate);
                        if (incoming) candidate.second = row;
                        else candidate.first = row;
                    } else {
                        if (!incoming || site.second >= 0)
                            throw new IOException("Duplicate marker ID in --"+name+" at BIM row "+(row+1));
                        String at = " at incoming BIM row "+(row+1);
                        if (candidate.chrom != site.chrom || candidate.bp != site.bp)
                            throw new IOException("Shared ID with conflicting coordinates"+at+". Reconcile assemblies first");
                        if (candidate.a1.equals(site.a2) && candidate.a2.equals(site.a1)) {
                            site.swap = true;
                            swaps++;
                        } else if (!candidate.a1.equals(site.a1) || !candidate.a2.equals(site.a2))
                            throw new IOException("Incompatible alleles"+at+". Verify biallelic status and strand first");
                        if (Double.parseDouble(site.cm) != Double.parseDouble(candidate.cm)) cmChanges++;
                        site.second = row;
                        shared++;
                    }
                    row++;
                }
            }
            if (row != (incoming ? second : first).variantCount()) throw new IOException("BIM count changed");
        }
        sorted.sort(Comparator.comparingInt((Site s) -> s.chrom).thenComparingInt(s -> s.bp));
        Site previous = null;
        for (Site site : sorted) {
            if (previous != null && previous.chrom == site.chrom && previous.bp == site.bp) tied++;
            previous = site;
        }
        if (tied > 0) warnings.add("WARNING. Distinct marker IDs at the same position remain separate. Review markers.tsv.");
        if (cmChanges > 0) warnings.add("WARNING. Genetic distances differ at " + cmChanges
                + " shared sites. The first BIM map takes precedence.");
        stats.put("variants_first", first.variantCount());
        stats.put("variants_second", second.variantCount());
        stats.put("variants_union", (long)sorted.size());
        stats.put("variants_shared",shared);
        stats.put("variants_swapped",swaps);
        stats.put("position_ties",tied);
        stats.put("different_genetic_positions",cmChanges);
        return sorted;
    }

    private static int code(byte[] row, int index) {
        return (row[index >>> 2] >>> (2 * (index & 3))) & 3;
    }

    // Apply precedence only to cells present in both panels. An absent row or column
    // differs from a physically present but missing (01) genotype in modes 4 and 5.
    private static int resolve(int old, int incoming, int mode) {
        return switch (mode) {
            case 1 -> old == 1 ? incoming : incoming == 1 || old == incoming ? old : 1;
            case 2 -> old == 1 ? incoming : old;
            case 3 -> incoming == 1 ? old : incoming;
            case 4 -> old;
            case 5 -> incoming;
            default -> throw new IllegalArgumentException("Expected merge mode 1-5");
        };
    }

    private static void process(PlinkBedDataset a, PlinkBedDataset b, Roster roster, List<Site> sites,
                                Path dir, int mode, boolean sharedOnly, Map<String,Long> stats,
                                List<String> warnings) throws IOException {
        boolean compare = mode >= 6;
        if (sharedOnly && stats.get("variants_shared") == 0)
            throw new IOException("No shared marker IDs. Reconcile naming and assembly before requesting shared sites");
        int size = roster.second.length;
        int firstSize = a.samples().size();
        long written = 0, reported = 0, conflicts = 0, oneMissing = 0, called = 0, missingOutput = 0;
        try (var markers = VariantScoreAnalysis.output(dir,"markers.tsv","SNP","CHR","BP","A1","A2","FIRST_ROW",
                        "SECOND_ROW","ALIGNMENT","NONMISSING_PAIRS","DISCORDANT","ONE_MISSING","OUTPUT_MISSING");
             TableWriter diff = compare ? VariantScoreAnalysis.output(dir,"differences.tsv","SNP","FID","IID","NEW","OLD") : null;
             var bim = compare ? null : Files.newBufferedWriter(dir.resolve("merged.bim"));
             var bed = compare ? null : new BufferedOutputStream(Files.newOutputStream(dir.resolve("merged.bed")))) {
            byte[] packed = new byte[(size+3)/4];
            if (!compare) bed.write(new byte[]{0x6c,0x1b,1});
            for (Site site : sites) {
                byte[] left = site.first < 0 ? null : a.readPackedRow(site.first);
                byte[] right = site.second < 0 ? null : b.readPackedRow(site.second);
                boolean include = !compare && (!sharedOnly || site.shared());
                int both = 0, discordant = 0, single = 0, missing = 0;
                if (include) Arrays.fill(packed,(byte)0);
                if (include || (compare && site.shared())) {
                    for (int i = 0; i < (compare ? firstSize : size); i++) {
                        int j = roster.second[i];
                        boolean hasOld = left != null && i < firstSize;
                        boolean hasNew = right != null && j >= 0;
                        if (compare && !hasNew) continue;
                        int old = hasOld ? code(left,i) : 1;
                        int next = hasNew ? code(right,j) : 1;
                        if (site.swap && (next == 0 || next == 3)) next = 3 - next;
                        if (hasOld && hasNew) {
                            boolean nonmissing = old != 1 && next != 1;
                            if (nonmissing) both++;
                            if (old != next) {
                                if (nonmissing) discordant++;
                                else single++;
                                if (compare && (mode == 6 || nonmissing)) {
                                    var person = a.samples().get(i);
                                    diff.printRecord(site.name,person.familyId(),person.individualId(),
                                            site.call(next),site.call(old));
                                    reported++;
                                }
                            }
                        }
                        if (include) {
                            int value = !hasOld ? next : !hasNew ? old : resolve(old, next, mode);
                            if (value == 1) missing++;
                            packed[i >>> 2] |= (byte)(value << (2 * (i & 3)));
                        }
                    }
                }
                if (include) {
                    bed.write(packed);
                    bim.write(site.chrom+"\t"+site.name+"\t"+site.cm+"\t"+site.bp+"\t"+site.a1+"\t"+site.a2+"\n");
                    written++;
                }
                String orientation = site.first < 0 ? "SECOND_ONLY" : site.second < 0 ? "FIRST_ONLY"
                        : site.swap ? "SWAPPED" : "SAME";
                markers.printRecord(site.name,site.chrom,site.bp,site.a1,site.a2,
                        site.first < 0 ? "" : site.first+1,site.second < 0 ? "" : site.second+1,
                        orientation,both,discordant,single,include ? missing : "");
                called += both;
                oneMissing += single;
                conflicts += discordant;
                missingOutput += missing;
            }
        }
        stats.put("overlapping_cells", stats.get("variants_shared") * roster.shared);
        stats.put("nonmissing_pairs",called);
        stats.put("discordant_nonmissing",conflicts);
        stats.put("one_missing",oneMissing);
        stats.put("both_missing",stats.get("overlapping_cells") - called - oneMissing);
        stats.put("differences_reported",reported);
        stats.put("variants_written",written);
        if (compare) warnings.add("Compare by SNP, FID and IID. PLINK 1.9.0 and 1.9.2 --indiv-sort 0 mislabeled samples "
                + "in some comparison controls. Recheck those reports with --indiv-sort ascii.");
        if (compare && called == 0)
            warnings.add("WARNING. No shared nonmissing calls. An empty report cannot establish concordance.");
        if (conflicts > 0)
            warnings.add("WARNING. " + conflicts + " nonmissing calls disagree. "
                    + (mode == 1 ? "They were set to missing. " : "")
                    + "Review markers.tsv and compare the inputs with mode 7 before analysis.");
        if (!compare) {
            if (!sharedOnly && written > stats.get("variants_shared"))
                warnings.add("Some sites occur in one panel only. Absent cells are missing. "
                        + "Consider --markers shared before ancestry or LD analysis.");
            stats.put("missing_output_genotypes",missingOutput);
            try (var check = PlinkBedDataset.open(dir.resolve("merged"),Set.of())) {
                if (check.samples().size() != size || check.variantCount() != written)
                    throw new IOException("Unexpected merged BED dimensions");
                check.readPackedRow(written-1);
            }
        }
    }
}
