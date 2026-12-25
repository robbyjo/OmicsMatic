/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedWriter;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import java.util.regex.Pattern;
import org.apache.commons.csv.CSVRecord;

/** Label-free evidence preparation and spectral counting in the artMS 1.18.0 workflow. */
final class ArtmsNative {
    private static final String FEATURES = "ProteinName\tPeptideSequence\tPrecursorCharge\tFragmentIon\tProductCharge\tIsotopeLabelType\tCondition\tBioReplicate\tRun\tFraction\tIntensity";
    private static final Pattern ACCESSION = Pattern.compile("(^sp|tr)\\|(.*)\\|.*");

    private record Key(String raw, String isotope, String condition, String replicate, String run, String fraction) {}
    private record Feature(String protein, String peptide, String charge, String isotope) {}
    private record Sample(String condition, String replicate, String run, String fraction) {}
    private record Observation(Feature feature, Sample sample, double intensity) {}
    private record CountKey(String protein, String condition, String replicate, String run) {}
    private record Join(String raw, String isotope) {}

    /** The R sum uses a wider accumulator where available. Keep a correction for small duplicate intensities. */
    private static final class Sum {
        private double total, correction;

        void add(double x) {
            double next = total + x;
            if (Double.isFinite(next)) {
                correction += Math.abs(total) >= Math.abs(x) ? (total - next) + x : (x - next) + total;
            } else {
                correction = 0;
            }
            total = next;
        }

        double value() {
            return total + correction;
        }
    }

    private static final class Keys {
        final Map<String,List<Key>> byRaw = new HashMap<>();
        final Set<String> conditions = new HashSet<>();
        int size;
    }

    private ArtmsNative() {}

    static Set<String> options(String op) {
        return switch (op) {
            case "prepare" -> Set.of("evidence","keys","out","protein-groups","contaminants","modification","contrasts","filters");
            case "spectral-counts" -> Set.of("evidence","keys","out");
            default -> throw new IllegalArgumentException("Unknown native artMS operation " + op);
        };
    }

    static void run(String op, Map<String,String> options, Path dir, Map<String,Object> manifest, List<String> warnings)
            throws Exception {
        process(op,options,dir,manifest,warnings,null);
    }

    static void quantify(Map<String,String> options, Path dir, Map<String,Object> manifest, List<String> warnings,
                         ArtmsDesign design) throws Exception {
        process("prepare",options,dir,manifest,warnings,design);
    }

    private static void process(String op, Map<String,String> options, Path dir, Map<String,Object> manifest,
                                List<String> warnings, ArtmsDesign design) throws Exception {
        Path evidence = GgdistData.file(options, "evidence", manifest);
        Keys keys = readKeys(GgdistData.file(options, "keys", manifest), warnings);
        manifest.put("artMS_source_version", "1.18.0");
        manifest.put("key_rows", keys.size);
        if (op.equals("spectral-counts")) spectralCounts(evidence, keys, dir, manifest, warnings);
        else if (op.equals("prepare")) prepare(evidence, keys, options, dir, manifest, warnings, design);
        else throw new IOException("Unknown native artMS operation " + op);
    }

    private static Keys readKeys(Path path, List<String> warnings) throws IOException {
        Keys keys = new Keys();
        try (var t = new ArtmsNativeTable(path)) {
            String raw = t.require("RawFile","Raw.file"), iso = t.require("IsotopeLabelType");
            String condition = t.require("Condition"), rep = t.require("BioReplicate"), run = t.require("Run");
            String fraction = t.find("Fraction","FractionKey");
            if (t.find("FractionKey") != null) {
                if (t.find("Fraction") != null) throw new IOException("Use only one of Fraction and FractionKey in keys");
                warnings.add("FractionKey is deprecated. Rename it to Fraction in the keys table.");
            }
            for (var r : t.rows) {
                t.check(r);
                var key = new Key(ArtmsNativeTable.design(r.get(raw)),ArtmsNativeTable.design(r.get(iso)),
                        ArtmsNativeTable.design(r.get(condition)),ArtmsNativeTable.design(r.get(rep)),
                        ArtmsNativeTable.design(r.get(run)),fraction == null ? null : ArtmsNativeTable.design(r.get(fraction)));
                keys.byRaw.computeIfAbsent(key.raw(), k -> new ArrayList<>()).add(key);
                keys.conditions.add(key.condition());
                keys.size++;
            }
        }
        if (keys.size == 0) throw new IOException("The artMS keys table has no run rows");
        return keys;
    }

    private static Set<String> selectedKeys(Keys keys, ArtmsDesign design, Map<String,Object> manifest) throws IOException {
        Set<String> selected = Set.copyOf(design.groups);
        for (var group : keys.byRaw.values()) for (var key : group) {
            if (!selected.contains(key.condition())) continue;
            if (!key.isotope().equals("L") || group.size()!=1)
                throw new IOException("Use one distinct light raw file per run. Check isotope labels and duplicate keys");
            design.addRun(key.run(),key.condition(),key.replicate());
        }
        design.validate(manifest);
        return selected;
    }

    private static boolean flag(Map<String,String> opts, String name) throws IOException {
        String value = opts.getOrDefault(name,"true");
        if (value.equalsIgnoreCase("true")) return true;
        if (value.equalsIgnoreCase("false")) return false;
        throw new IOException("Use true or false for --" + name);
    }

    private static Set<String> contrastConditions(Path path, Set<String> all) throws IOException {
        List<String> lines;
        try (var reader = GwasE2gTsv.open(path)) { lines = reader.lines().filter(s -> !s.isEmpty()).toList(); }
        if (lines.isEmpty()) throw new IOException("The artMS contrasts file is empty");
        boolean old = lines.get(0).contains("\t");
        Set<String> result = new HashSet<>();
        for (String line : lines.subList(old ? 1 : 0,lines.size())) {
            String label = (old ? line.split("\t",-1)[0] : line).strip();
            if (!label.matches("[A-Za-z0-9_]+-[A-Za-z0-9_]+"))
                throw new IOException("Use a single artMS ConditionA-ConditionB label per contrast: " + label);
            for (String id : label.split("-")) {
                if (!all.contains(id)) throw new IOException("Contrast condition absent from keys: " + id);
                result.add(id);
            }
        }
        if (result.isEmpty()) throw new IOException("The artMS contrasts file contains no contrast rows");
        return result;
    }

    static String accession(String source) {
        String[] groups = source.split(";");
        for (int i=0; i<groups.length; i++) groups[i] = ACCESSION.matcher(groups[i]).replaceAll("$2");
        return String.join(";",groups);
    }

    private static void prepare(Path evidence, Keys keys, Map<String,String> opts, Path dir,
                                Map<String,Object> manifest, List<String> warnings, ArtmsDesign design) throws Exception {
        boolean filters = flag(opts,"filters"), contaminants = filters && flag(opts,"contaminants");
        String groups = opts.getOrDefault("protein-groups","remove");
        if (!Set.of("keep","remove").contains(groups)) throw new IOException("Use remove or keep for --protein-groups");
        String mod = opts.getOrDefault("modification","AB");
        String keyword = switch (mod) {
            case "AB","APMS" -> null;
            case "PH" -> "Phospho";
            case "UB" -> "GlyGly";
            case "AC" -> "Acetyl";
            default -> throw new IOException("Use AB, APMS, PH, UB or AC for --modification");
        };
        Set<String> selected = design!=null ? selectedKeys(keys,design,manifest) : opts.containsKey("contrasts")
                ? contrastConditions(GgdistData.file(opts,"contrasts",manifest),keys.conditions) : keys.conditions;

        // The upstream keyed inner join sorts by raw file and isotope, with stable within-key observation order.
        var byJoin = new TreeMap<Join,List<Observation>>(Comparator.comparing(Join::raw).thenComparing(Join::isotope));
        var seenRaw = new HashSet<String>();
        long evidenceRows=0, matches=0, unmatched=0, belowOne=0;
        boolean measured=false;
        try (var t = new ArtmsNativeTable(evidence)) {
            String raw=t.require("RawFile","Raw.file"), iso=t.find("IsotopeLabelType"), proteins=t.require("Proteins");
            String peptide=t.require("Modified.sequence"), charge=t.require("Charge"), intensity=t.require("Intensity");
            String razor=filters && groups.equals("remove") ? t.require("Leading.razor.protein","Leading.Razor.Protein") : null;
            String mods=filters && keyword!=null ? t.require("Modifications") : null, fraction=t.find("Fraction");
            for (String conflicting : List.of("Condition","BioReplicate","Run"))
                if (t.find(conflicting)!=null) throw new IOException("Keep " + conflicting + " in keys only; the artMS join needs an unambiguous column");
            for (var r : t.rows) {
                t.check(r); evidenceRows++;
                String rawId=r.get(raw), isotope=iso==null ? "L" : r.get(iso);
                seenRaw.add(rawId);
                double amount=ArtmsNativeTable.numeric(r.get(intensity));
                measured |= !Double.isNaN(amount);
                boolean matched=false;
                String protein=r.get(proteins);
                boolean discard=contaminants && (protein.isEmpty() || protein.contains("CON__") || protein.contains("REV__"));
                for (Key k : keys.byRaw.getOrDefault(rawId,List.of())) {
                    if (!k.isotope().equals(isotope)) continue;
                    matched=true; matches++;
                    if (discard || !selected.contains(k.condition()) || (mods!=null && !r.get(mods).contains(keyword))) continue;
                    String id=razor==null ? protein : accession(r.get(razor));
                    String frac=k.fraction()!=null ? k.fraction() : fraction!=null ? ArtmsNativeTable.design(r.get(fraction)) : "1";
                    var feature=new Feature(ArtmsNativeTable.field(id), ArtmsNativeTable.field(r.get(peptide)).replace("_",""),
                            ArtmsNativeTable.field(r.get(charge)), isotope);
                    var sample=new Sample(k.condition(),k.replicate(),k.run(),frac);
                    byJoin.computeIfAbsent(new Join(rawId,isotope),x -> new ArrayList<>())
                            .add(new Observation(feature,sample,amount<1 ? Double.NaN : amount));
                    if (amount<1) belowOne++;
                }
                if (!matched) unmatched++;
            }
        }
        if (!measured) throw new IOException("The evidence Intensity column contains no measurements");
        if (matches > evidenceRows + keys.size && keys.byRaw.values().stream().anyMatch(list -> list.size()>1))
            throw new IOException("Repeated run keys expand the join beyond the artMS data.table Cartesian limit. Check the keys.");
        if (byJoin.isEmpty()) throw new IOException("No evidence remains after matching raw-file/isotope keys and applying the selected filters and contrasts");
        var data=new LinkedHashMap<Feature,Map<Sample,Sum>>();
        var samples=new LinkedHashSet<Sample>();
        long duplicate=0;
        for (var observations : byJoin.values()) for (var o : observations) {
            samples.add(o.sample());
            var intensities=data.computeIfAbsent(o.feature(),ignored -> new HashMap<>());
            if (intensities.containsKey(o.sample())) duplicate++;
            intensities.computeIfAbsent(o.sample(), ignored -> new Sum()).add(o.intensity());
        }
        long missing=0;
        try (BufferedWriter out=Files.newBufferedWriter(dir.resolve("msstats-input.tsv"))) {
            out.write(FEATURES);out.newLine();
            for (var entry : data.entrySet()) {
                Feature f=entry.getKey();
                for (Sample s : samples) {
                    Sum total = entry.getValue().get(s);
                    double v = total == null ? Double.NaN : total.value();
                    if (Double.isNaN(v) || v==0) { v=Double.NaN; missing++; }
                    out.write(String.join("\t",f.protein(),f.peptide(),f.charge(),"NA","NA",f.isotope(),
                            s.condition(),s.replicate(),s.run(),s.fraction(),ArtmsNativeTable.format(v)));
                    out.newLine();
                }
            }
        }
        joinReport(keys,seenRaw,unmatched,warnings);
        manifest.put("evidence_rows",evidenceRows);manifest.put("joined_rows",matches);
        manifest.put("retained_features",data.size());manifest.put("observed_run_fraction_groups",samples.size());
        manifest.put("collapsed_duplicate_rows",duplicate);manifest.put("retained_values_below_one",belowOne);
        manifest.put("missing_output_intensities",missing);manifest.put("output_rows",(long)data.size()*samples.size());
    }

    private static void joinReport(Keys keys, Set<String> seen, long unmatched, List<String> warnings) {
        if (unmatched>0) warnings.add(unmatched + " evidence rows had no matching key and were omitted. Check raw-file and isotope identifiers.");
        long unused=keys.byRaw.keySet().stream().filter(raw -> !seen.contains(raw)).count();
        if (unused>0) warnings.add(unused + " raw files in keys had no evidence rows. A run must have retained evidence to appear in the output.");
    }

    private static Comparator<String> levelOrder(Collection<String> labels) {
        if (labels.stream().allMatch(s -> s.matches("[+-]?[0-9]+")))
            return Comparator.comparing((String s) -> new java.math.BigInteger(s)).thenComparing(Comparator.naturalOrder());
        return Comparator.naturalOrder();
    }

    private static void spectralCounts(Path evidence, Keys keys, Path dir, Map<String,Object> manifest, List<String> warnings)
            throws IOException {
        var totals=new HashMap<CountKey,Sum>();var seen=new HashSet<String>();
        long unmatched=0;boolean measured=false;
        try (var t=new ArtmsNativeTable(evidence)) {
            String raw=t.require("RawFile","Raw.file"), proteins=t.require("Proteins"), count=t.require("MS.MS.count");
            String intensity=t.require("Intensity");
            for (var r : t.rows) {
                t.check(r);String rawId=r.get(raw);seen.add(rawId);
                measured |= !Double.isNaN(ArtmsNativeTable.numeric(r.get(intensity)));
                var design=keys.byRaw.getOrDefault(rawId,List.of());
                if (design.isEmpty()) unmatched++;
                double value=ArtmsNativeTable.numeric(r.get(count));
                if (Double.isNaN(value) || r.get(proteins).equals("NA")) continue;
                String protein = ArtmsNativeTable.field(r.get(proteins));
                for (Key k : design) {
                    CountKey group = new CountKey(protein,k.condition(),k.replicate(),k.run());
                    totals.computeIfAbsent(group, ignored -> new Sum()).add(value);
                }
            }
        }
        if (!measured) throw new IOException("The evidence Intensity column contains no measurements");
        if (totals.isEmpty()) throw new IOException("No labeled MS/MS counts remain to aggregate. Check the evidence and keys.");
        List<CountKey> order=new ArrayList<>(totals.keySet());
        order.sort(Comparator.comparing(CountKey::run,levelOrder(order.stream().map(CountKey::run).toList()))
                .thenComparing(CountKey::replicate,levelOrder(order.stream().map(CountKey::replicate).toList()))
                .thenComparing(CountKey::condition,levelOrder(order.stream().map(CountKey::condition).toList()))
                .thenComparing(CountKey::protein));
        try (BufferedWriter out=Files.newBufferedWriter(dir.resolve("spectral-counts.tsv"))) {
            out.write("AllCondition\tProteins\tspectral_counts");out.newLine();
            for (CountKey k : order) {
                out.write(String.join("_",k.condition(),k.replicate(),k.run()) + "\t" + k.protein() + "\t" +
                        ArtmsNativeTable.format(totals.get(k).value()));out.newLine();
            }
        }
        joinReport(keys,seen,unmatched,warnings);
        manifest.put("count_groups",totals.size());
    }
}
