/* Copyright (C) 2026 JLinAlg contributors
 * SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.math.BigDecimal;
import java.nio.file.Path;
import java.util.*;

import org.jlinalg.genetics.PlinkBedDataset;
import org.jlinalg.genetics.PlinkBedLdClumper;

import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.FollowupSupport.required;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Per-trait regional leads, optional independent LD partitions and physical merges. */
final class PlinkLeads {
    private PlinkLeads() {}

    static final String HELP = """
        plink-clump leads --input ASSOCIATIONS.tsv --genome-build GRCh37|GRCh38
          --scope trait|pooled --out NEW [--metric p|neg_log10_p|preselected] [--round N]
          [--cutoff VALUE --boundary strict|inclusive] [--lead-bp N]
          [--bfile BED_PREFIX [--keep FID_IID] | --ld-panels PANELS.tsv] [--r2-list 0.9,0.6 --kb 250]
          [--locus-pad-bp N [--locus-min-bp 0|1]]
          [--span point|members|input] [--flank-bp N] [--merge-bp N --gap lt|le]
          [--primary-cutoff VALUE --prior-bp N --prior-basis index|members
           --prior-include all|supported]
        For preselected indexes omit the metric column. No ranking or LD selection is applied.
        Padding applies after merging. The default minimum locus coordinate is 1.
        --ld-panels uses the maximum finite haplotype r² per tested pair.
        See docs/literature/plink-panel-ld.md and inspect ld-evidence.tsv.
        For two-stage LD clumping use --scope trait and --cutoff with --boundary strict.
        Review signals.tsv and held.tsv. See docs/literature/gwas-groups.md.
        One row per trait and variant. Include trait, chr, pos, id and the chosen metric.
        Use --round with quantitative scans. --span input also requires start and end.
        Optional lead suppression is inclusive, within trait and chromosome, before LD.
        LD cutoffs are independent. Pooling preserves every contributing trait.
        Merge gaps use endpoint differences and transitive union. Inspect loci.tsv,
        membership.tsv, suppressed.tsv and WARNINGS.md. See docs/literature/plink-leads.md.
        """;

    private static final Set<String> ALLOWED = Set.of("input","genome-build","scope","out","metric","round",
            "cutoff","boundary","lead-bp","bfile","r2-list","kb","keep","span","flank-bp","merge-bp","gap",
            "ld-panels","locus-pad-bp","locus-min-bp","primary-cutoff","prior-bp","prior-basis","prior-include");
    record Hit(String trait, int chr, int pos, String id, String value, BigDecimal order,
                       int start, int end, long line) {}
    private record Key(String trait, String id) {}
    private record Place(int chr, int pos) {}
    private record Group(String name, int chr) {}
    record Plan(String metric, BigDecimal limit, boolean strict, boolean pooled, int round,
                        int lead, String span, int flank, int merge, boolean less, List<Double> cutoffs, int radius,
                int pad, int minimum) {
        boolean preselected() { return metric.equals("preselected"); }
    }
    record Member(Hit hit, Hit index, double ld) {}
    record Block(long start, long end, Hit lead, List<Member> members) {}
    private static final Comparator<Hit> PRIORITY = Comparator.comparing(Hit::order).thenComparingLong(Hit::line);

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 1 || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            var opts = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length), ALLOWED);
            return VariantScoreAnalysis.execute("plink-clump", "leads", opts, out, err,
                    (dir, manifest, warnings) -> execute(opts, dir, manifest, warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". Review plink-clump leads --help.");
            return 2;
        }
    }

    static int distance(Map<String,String> opts, String key, int fallback) throws IOException {
        if (!opts.containsKey(key)) return fallback;
        int value = Integer.parseInt(required(opts, key));
        if (value < 0) throw new IOException("--" + key + " requires a nonnegative integer");
        return value;
    }

    static String choice(Map<String,String> o, String key, String fallback, String... allowed) throws IOException {
        String value = fallback == null ? required(o, key) : o.getOrDefault(key, fallback);
        if (!List.of(allowed).contains(value)) throw new IOException("Check --" + key + ". Choose " + String.join(" or ", allowed));
        return value;
    }

    // Decimal ordering preserves P values below Double.MIN_VALUE. A printed zero
    // has lost the ordering information needed for selecting a sentinel.
    static BigDecimal order(String s, String metric) throws IOException {
        if (s.length() > 128) throw new IOException("Excessive metric precision");
        BigDecimal value = new BigDecimal(s);
        if (Math.abs((long)value.scale()) > 100000 || value.signum() < 0) throw new IOException("Invalid " + metric);
        if (metric.equals("neg_log10_p")) return value.negate();
        if (value.signum() == 0 || value.compareTo(BigDecimal.ONE) > 0)
            throw new IOException("Require 0 < p <= 1. For underflow supply --metric neg_log10_p");
        return value;
    }

    private static Plan plan(Map<String,String> opts) throws IOException {
        choice(opts, "genome-build", null, "GRCh37", "GRCh38");
        String metric = choice(opts, "metric", "p", "p", "neg_log10_p", "preselected");
        if (metric.equals("preselected") && !Collections.disjoint(opts.keySet(),
                List.of("round","cutoff","boundary","lead-bp","r2-list","bfile","ld-panels","kb","keep")))
            throw new IOException("Use preselected for geometry only. Omit ranking, selection and LD options");
        int pad = distance(opts,"locus-pad-bp",0);
        int minimum = Integer.parseInt(choice(opts,"locus-min-bp","1","0","1"));
        if (opts.containsKey("locus-min-bp") && !opts.containsKey("locus-pad-bp"))
            throw new IOException("--locus-min-bp requires --locus-pad-bp");
        boolean pooled = choice(opts, "scope", null, "trait", "pooled").equals("pooled");
        if (opts.containsKey("cutoff") != opts.containsKey("boundary"))
            throw new IOException("Specify --cutoff and --boundary together");
        BigDecimal limit = opts.containsKey("cutoff") ? order(required(opts, "cutoff"), metric) : null;
        boolean strict = choice(opts, "boundary", "strict", "strict", "inclusive").equals("strict");
        String span = choice(opts, "span", "point", "point", "members", "input");
        if (opts.containsKey("merge-bp") != opts.containsKey("gap"))
            throw new IOException("Specify --merge-bp and --gap together");
        boolean less = choice(opts, "gap", "le", "lt", "le").equals("lt");
        int round = opts.containsKey("round") ? positive(required(opts, "round"), "round") : 0;
        List<Double> cuts = new ArrayList<>();
        int radius = 0;
        if (opts.containsKey("r2-list")) {
            if (!opts.containsKey("ld-panels")) required(opts, "bfile");
            required(opts, "kb");
            radius = PlinkClumpCli.Options.parse(opts).radius();
            for (String s : required(opts, "r2-list").split(",", -1)) {
                double r2 = PlinkClumpTable.parseProbability(s, "--r2-list");
                if (r2 == 0) r2 = 0.0; // Treat negative zero as the same cutoff.
                if (r2 == 1 || cuts.contains(r2) || cuts.size() >= 16)
                    throw new IOException("Use up to sixteen distinct r2 thresholds from 0 to below 1");
                cuts.add(r2);
            }
        } else if (opts.containsKey("ld-panels") || opts.containsKey("bfile") || opts.containsKey("keep") || opts.containsKey("kb") || span.equals("members")) {
            throw new IOException("Panel options and member spans require --r2-list, --kb and either --bfile or --ld-panels");
        }
        return new Plan(metric, limit, strict, pooled, round, distance(opts, "lead-bp", -1), span,
                distance(opts, "flank-bp", 0), distance(opts, "merge-bp", -1), less, cuts, radius, pad, minimum);
    }

    private static List<Hit> read(Pin file, Plan p, Map<String,Object> manifest) throws IOException {
        var hits = new ArrayList<Hit>();
        var unique = new HashSet<Key>();
        var coordinates = new HashMap<String,Place>();
        long scanned = 0, eligible = 0;
        String[] header = p.preselected() ? new String[]{"trait","chr","pos","id"}
                : new String[]{"trait","chr","pos","id",p.metric};
        try (var in = open(file.path(), header)) {
            if (in.getHeaderNames().contains("round") != (p.round > 0))
                throw new IOException("Specify --round exactly when the input contains round");
            if (p.span.equals("input") && !in.getHeaderNames().containsAll(List.of("start","end")))
                throw new IOException("--span input requires inclusive start and end columns");
            for (var row : in) {
                scanned++;
                if (p.round > 0 && positive(field(row, "round"), "round") != p.round) continue;
                eligible++;
                String value = p.preselected() ? "NA" : field(row, p.metric);
                BigDecimal key = p.preselected() ? BigDecimal.ZERO : order(value, p.metric);
                if (p.limit != null) {
                    int comparison = key.compareTo(p.limit);
                    if (comparison > 0 || (comparison == 0 && p.strict)) continue;
                }
                String trait = field(row, "trait"), id = field(row, "id");
                if (trait.length() > 512 || !trait.equals(trait.strip()) || trait.chars().anyMatch(Character::isISOControl)
                        || id.length() > 1000 || id.equals(".") || !id.matches("\\S+"))
                    throw new IOException("Check trait and marker ID at row " + scanned);
                int chr = positive(field(row, "chr"), "chr"), pos = positive(field(row, "pos"), "pos");
                if (chr > 22) throw new IOException("Use numeric human autosomes 1 to 22");
                int start = p.span.equals("input") ? positive(field(row, "start"), "start") : pos;
                int end = p.span.equals("input") ? positive(field(row, "end"), "end") : pos;
                if (start > pos || pos > end) throw new IOException("Interval excludes the lead at " + id);
                if (!unique.add(new Key(trait, id))) throw new IOException("Duplicate trait and ID at " + id);
                var old = coordinates.putIfAbsent(id, new Place(chr,pos));
                if (old != null && (old.chr != chr || old.pos != pos))
                    throw new IOException("Conflicting coordinates for " + id);
                if (hits.size() >= 500000) throw new IOException("More than 500000 qualifying pairs. Check --cutoff");
                hits.add(new Hit(trait, chr, pos, id, value, key, start, end, scanned));
            }
        }
        if (eligible == 0) throw new IOException("No input records in the requested round. Check --round and the table");
        manifest.put("input_rows", scanned);
        manifest.put("selected_round_rows", eligible);
        manifest.put("threshold_pass", hits.size());
        hits.sort(PRIORITY);
        return hits;
    }

    private static List<Hit> select(List<Hit> sorted, Plan p, Path dir) throws IOException {
        var selected = new ArrayList<Hit>();
        var accepted = new HashMap<Group,TreeMap<Long,Hit>>();
        try (var kept = output(dir,"leads.tsv","trait","chr","pos","id",p.metric,"row");
             var omit = output(dir,"suppressed.tsv","trait","chr","pos","id",p.metric,"row","retained_id","distance_bp")) {
            for (var h : sorted) {
                if (p.lead >= 0) {
                    var tree = accepted.computeIfAbsent(new Group(h.trait,h.chr), k -> new TreeMap<>());
                    var near = tree.subMap((long)h.pos-p.lead, true, (long)h.pos+p.lead, true);
                    if (!near.isEmpty()) {
                        Hit owner = Collections.min(near.values(), PRIORITY);
                        omit.printRecord(h.trait,h.chr,h.pos,h.id,h.value,h.line,owner.id,Math.abs(owner.pos-h.pos));
                        continue;
                    }
                    tree.put((long)h.pos,h);
                }
                kept.printRecord(h.trait,h.chr,h.pos,h.id,h.value,h.line);
                selected.add(h);
            }
        }
        return selected;
    }

    private static void execute(Map<String,String> opts, Path dir, Map<String,Object> manifest,
                                List<String> warnings) throws Exception {
        Plan p = plan(opts);
        PlinkTiers.Policy policy = PlinkTiers.policy(opts,p);
        var files = new LinkedHashMap<String,Pin>();
        files.put("input", input(opts, "input"));
        var sources = PlinkLdPanels.sources(opts,files);
        if (p.preselected()) warnings.add("Geometry only. Supplied indexes bypass ranking and LD selection. Sentinel fields are NA.");
        manifest.put("post_merge_padding_bp",p.pad);
        manifest.put("minimum_locus_bp",p.minimum);
        Path prefix = null;
        if (!p.cutoffs.isEmpty() && sources.isEmpty()) {
            prefix = Path.of(required(opts, "bfile"));
            for (String ext : List.of("bed","bim","fam")) files.put(ext, Pin.read(Path.of(prefix+"."+ext)));
            if (opts.containsKey("keep")) files.put("keep", input(opts,"keep"));
        }
        var hashes = new LinkedHashMap<String,String>();
        files.forEach((k,v) -> hashes.put(k,v.sha256()));
        manifest.put("input_sha256", hashes);
        var hits = read(files.get("input"), p, manifest);
        var leads = select(hits, p, dir);
        manifest.put("retained_pairs", leads.size());
        manifest.put("suppressed_pairs", hits.size()-leads.size());
        var groups = new LinkedHashMap<Group,List<Hit>>();
        var ids = new HashSet<String>();
        for (var h : leads) {
            groups.computeIfAbsent(new Group(p.pooled ? "all" : h.trait, h.chr), k -> new ArrayList<>()).add(h);
            ids.add(h.id);
        }
        manifest.put("retained_markers", ids.size());
        if (leads.isEmpty()) warnings.add("WARNING. No qualifying leads. Check the metric, cutoff and boundary.");
        var bounds = new PlinkBedDataset.Limits(1000000,50000000,500000,8L << 30,768L << 20,16384);
        try (var bed = prefix == null ? null : PlinkBedDataset.open(prefix, ids, bounds);
             var panels = PlinkLdPanels.open(sources, sources.isEmpty() ? List.of() :
                     leads.stream().map(h -> new PlinkLdPanels.Locus(h.id,h.chr,h.pos)).toList(),
                     p.radius,dir,manifest,warnings);
             var loci = output(dir,"loci.tsv","r2_cutoff","scope","locus","chr","start","end","lead_trait",
                     "lead_id","lead_pos",p.metric,"blocks","variants","pairs");
             var members = output(dir,"membership.tsv","r2_cutoff","scope","locus","trait","chr","pos","id",
                     p.metric,"row","index_trait","index_id","r2_to_index","sentinel");
             var signals = policy == null ? null : output(dir,"signals.tsv","r2_cutoff","locus","tier",
                     "trait","chr","pos","id",p.metric,"other_markers","support","called","mac","panel");
             var held = policy == null ? null : output(dir,"held.tsv","r2_cutoff","trait","chr","pos","id",
                     p.metric,"row","reason","prior_index","prior_anchor","distance_bp")) {
            var variants = new HashMap<String,PlinkBedDataset.Variant>();
            int[] founders = null;
            if (panels != null) manifest.put("ld_bp_radius_inclusive", p.radius);
            if (bed != null) {
                for (var v : bed.selectedVariants()) variants.put(v.id(), v);
                for (var h : leads) {
                    var v = variants.get(h.id);
                    if (v.position() != h.pos || !v.chromosome().equals(Integer.toString(h.chr)))
                        throw new IOException("BIM coordinate mismatch for " + h.id + ". Check build and IDs");
                }
                founders = PlinkClumpCli.founders(bed, PlinkClumpCli.selection(files.get("keep"), true), warnings);
                manifest.put("selected_founders", founders.length);
                manifest.put("ld_bp_radius_inclusive", p.radius);
            }
            var runs = new ArrayList<Map<String,Object>>();
            for (double cutoff : p.cutoffs.isEmpty() ? List.of(-1.0) : p.cutoffs) {
                var pass = new Pass(p, bed, variants, founders, panels, cutoff, loci, members);
                var tiers = policy == null ? null : new PlinkTiers(policy,signals,held);
                for (var group : groups.entrySet()) pass.group(group.getKey(), group.getValue(), tiers);
                int heldCount = tiers == null ? 0 : tiers.finish(pass,manifest,warnings);
                if (pass.written + heldCount != leads.size()) throw new IOException("Incomplete membership assignment");
                if (pass.undefined > 0) warnings.add("WARNING. Undefined LD for " + pass.undefined
                        + " compared pairs at r2 " + cutoff + ". No assignment for those pairs. Check founder calls.");
                if (pass.ties > 0) warnings.add("WARNING. Tied index scores at r2 " + cutoff
                        + ". Check BIM order and input row order.");
                runs.add(Map.of("r2",pass.label(),"loci",pass.number,"members",pass.written,
                        "undefined_ld",pass.undefined,"compared_pairs",pass.compared,"index_ties",pass.ties));
            }
            manifest.put("partitions", runs);
        }
        for (Pin pin : files.values()) {
            pin.check();
            if (!pin.sha256().equals(FollowupSupport.hash(pin.path()))) throw new IOException("Input changed during grouping");
        }
    }

    /** Fresh assignments for each cutoff. Each association is reported as a member or held once per pass. */
    static final class Pass {
        final Plan plan;
        final PlinkBedDataset bed;
        final Map<String,PlinkBedDataset.Variant> variants;
        final int[] founders;
        final PlinkLdPanels panels;
        final double cutoff;
        final VariantScoreAnalysis.TableWriter loci, members;
        int number, written, ties;
        long compared, undefined;

        Pass(Plan plan, PlinkBedDataset bed, Map<String,PlinkBedDataset.Variant> variants, int[] founders,
             PlinkLdPanels panels, double cutoff, VariantScoreAnalysis.TableWriter loci, VariantScoreAnalysis.TableWriter members) {
            this.panels = panels;
            this.plan = plan;
            this.bed = bed;
            this.variants = variants;
            this.founders = founders;
            this.cutoff = cutoff;
            this.loci = loci;
            this.members = members;
        }

        String label() { return bed == null && panels == null ? "none" : Double.toString(cutoff); }

        void group(Group key, List<Hit> rows, PlinkTiers tiers) throws IOException {
            List<Block> blocks = new ArrayList<>();
            if (bed == null && panels == null) {
                for (Hit h : rows) blocks.add(block(h,List.of(new Member(h,h,Double.NaN))));
            } else {
                if (tiers == null) clump(rows, blocks);
                else tiers.clump(this, rows, blocks);
            }
            blocks.sort(Comparator.comparingLong(Block::start).thenComparingLong(Block::end)
                    .thenComparing(Block::lead, PRIORITY));
            for (int i = 0; i < blocks.size();) {
                Block first = blocks.get(i);
                long end = first.end;
                int stop = i+1;
                Hit lead = first.lead;
                while (plan.merge >= 0 && stop < blocks.size()) {
                    Block next = blocks.get(stop);
                    long distance = next.start-end;
                    if (plan.less ? distance >= plan.merge : distance > plan.merge) break;
                    end = Math.max(end, next.end);
                    if (PRIORITY.compare(next.lead, lead) < 0) lead = next.lead;
                    stop++;
                }
                number++;
                if (tiers != null) tiers.signal(this,first);
                int count = 0;
                var distinct = new HashSet<String>();
                for (int j = i; j < stop; j++) {
                    for (Member m : blocks.get(j).members) {
                        Hit h = m.hit;
                        distinct.add(h.id);
                        count++;
                        written++;
                        members.printRecord(label(),key.name,number,h.trait,h.chr,h.pos,h.id,h.value,h.line,
                                m.index.trait,m.index.id,Double.isNaN(m.ld) ? "NA" : m.ld,plan.preselected() ? "NA" : h == lead);
                    }
                }
                // Padding is for reporting. It must never absorb another index into the locus.
                boolean geometry = plan.preselected();
                loci.printRecord(label(),key.name,number,key.chr,Math.max(plan.minimum,first.start-plan.pad),
                        end+plan.pad,geometry ? "NA" : lead.trait,geometry ? "NA" : lead.id,
                        geometry ? "NA" : lead.pos,lead.value,stop-i,distinct.size(),count);
                i = stop;
            }
        }

        private Block block(Hit index, List<Member> assigned) {
            long start = index.start, end = index.end;
            if (!plan.span.equals("point")) {
                for (var m : assigned) {
                    start = Math.min(start,m.hit.start);
                    end = Math.max(end,m.hit.end);
                }
            }
            return new Block(Math.max(1L,start-plan.flank),end+plan.flank,index,assigned);
        }

        void clump(List<Hit> rows, List<Block> blocks) throws IOException {
            var associations = new LinkedHashMap<String,List<Hit>>();
            for (Hit h : rows) associations.computeIfAbsent(h.id, k -> new ArrayList<>()).add(h);
            var candidates = new ArrayList<Hit>();
            // All rows are already ordered by significance and then input row.
            for (var group : associations.values()) candidates.add(group.get(0));
            candidates.sort(Comparator.comparing(Hit::order).thenComparingLong(h ->
                    panels == null ? variants.get(h.id).ordinal() : panels.ordinal(h.id)));
            var positions = new TreeMap<Long,List<Hit>>();
            BigDecimal previous = null;
            for (var h : candidates) {
                positions.computeIfAbsent((long)h.pos,k -> new ArrayList<>()).add(h);
                if (previous != null && h.order.compareTo(previous) == 0) ties++;
                previous = h.order;
            }
            var assigned = new HashSet<String>();
            for (Hit index : candidates) {
                if (!assigned.add(index.id)) continue;
                var cluster = new ArrayList<Member>();
                for (Hit h : associations.get(index.id)) cluster.add(new Member(h,index,1));
                byte[] anchor = panels == null ? bed.readPackedRow(variants.get(index.id)) : null;
                var near = positions.subMap((long)index.pos-plan.radius,true,(long)index.pos+plan.radius,true);
                for (var at : near.values()) for (Hit other : at) {
                    if (assigned.contains(other.id)) continue;
                    compared++;
                    double ld = panels == null
                            ? PlinkBedLdClumper.packedFounderRSquared(anchor, bed.readPackedRow(variants.get(other.id)), founders)
                            : panels.compare(index.id,other.id,cutoff);
                    if (!Double.isFinite(ld)) {
                        undefined++;
                        continue;
                    }
                    if (ld <= cutoff) continue;
                    assigned.add(other.id);
                    for (Hit h : associations.get(other.id)) cluster.add(new Member(h,index,ld));
                }
                blocks.add(block(index,cluster));
            }
        }
    }
}
