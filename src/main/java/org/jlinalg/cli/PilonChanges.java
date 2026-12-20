/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashMap;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.Set;
import java.util.regex.Pattern;

/** Reads the four fields emitted by Pilon GenomeRegion.writeChanges. */
final class PilonChanges {
    static final String HELP = """
        pilon changes --changes FILE[.gz] [--draft FASTA[.gz] --polished FASTA[.gz]] [--unreported fail|audit] --out NEW
        Read one complete Pilon round, including an empty change file. Report both coordinate
        systems, substitutions, indels and replacements in events.tsv, scaffolds.tsv and summary.tsv.
        Supply both full FASTAs to check every allele and all bases outside changes in fasta-check.tsv.
        Strict checking fails on unreported differences. Audit lists discordant aligned bases in both coordinate systems.
        """;
    private static final Pattern ALLELE = Pattern.compile("[ACGTRYSWKMBDHVNacgtryswkmbdhvn]+");
    private static final Pattern POSITION = Pattern.compile("([1-9][0-9]*)(?:-([1-9][0-9]*))?");
    private static final String METRICS = "events\tsnv_transition\tsnv_transversion\tsnv_ambiguous\tinsertion\tdeletion"
            + "\tequal_length_replacement\tlength_changing_replacement\tidentical\told_bases\tnew_bases"
            + "\tnet_length_bp\told_N_bases\tnew_N_bases";
    enum Kind { SNV_TRANSITION, SNV_TRANSVERSION, SNV_AMBIGUOUS, INSERTION, DELETION,
        EQUAL_LENGTH_REPLACEMENT, LENGTH_CHANGING_REPLACEMENT, IDENTICAL }
    record Side(String coordinate, String scaffold, long start, String allele) {
        long end() { return Math.addExact(start, allele.length()); }
        String display() { return allele.isEmpty() ? "." : allele; }
    }
    record Edit(Side oldSide, Side newSide, Kind kind) {
        long delta() { return (long) newSide.allele().length() - oldSide.allele().length(); }
    }
    record Ledger(List<Edit> edits, Map<String,List<Edit>> byDraft) {}
    private PilonChanges() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 1 || Arrays.asList(args).contains("--help")) { out.print(HELP); return 0; }
        try {
            var opts = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length), Set.of("changes","draft","polished","unreported","out"));
            return VariantScoreAnalysis.execute("pilon", "changes", opts, out, err,
                    (work, manifest, warnings) -> report(opts, work, manifest, warnings));
        } catch (Exception ex) { err.println("FAIL2. " + ex.getMessage()); return 2; }
    }

    static int validate(Path changes, Path draft, Path polished) throws IOException {
        Ledger ledger = read(changes);
        PilonFastaCheck.compare(ledger, draft, polished, null);
        return ledger.edits().size();
    }

    record Audit(int verifiedEvents, long unreportedBases) {}

    static Audit auditOriginal(Path changes, Path draft, Path polished, Path differences) throws IOException {
        Ledger ledger = read(changes);
        var checked = PilonFastaCheck.compare(ledger, draft, polished, differences);
        return new Audit(ledger.edits().size(), checked.unreportedBases());
    }

    private static Side side(String coordinate, String field) throws IOException {
        String allele = field.equals(".") ? "" : field;
        if (!allele.isEmpty() && !ALLELE.matcher(allele).matches()) throw new IOException("Invalid IUPAC allele " + field);
        int split = coordinate.lastIndexOf(':');
        if (split < 1) throw new IOException("Missing scaffold or position in " + coordinate);
        var position = POSITION.matcher(coordinate.substring(split + 1));
        if (!position.matches()) throw new IOException("Invalid one-based coordinate " + coordinate);
        long start = Long.parseLong(position.group(1));
        String end = position.group(2);
        if ((allele.length() >= 2) != (end != null)
                || (end != null && Math.addExact(start, allele.length() - 1L) != Long.parseLong(end)))
            throw new IOException("Coordinate span disagrees with allele length at " + coordinate);
        return new Side(coordinate, coordinate.substring(0, split), start - 1, allele);
    }

    private static Kind kind(String was, String now) {
        String a = was.toUpperCase(Locale.ROOT), b = now.toUpperCase(Locale.ROOT);
        if (a.equals(b)) return Kind.IDENTICAL;
        if (a.isEmpty()) return Kind.INSERTION;
        if (b.isEmpty()) return Kind.DELETION;
        if (a.length() != b.length()) return Kind.LENGTH_CHANGING_REPLACEMENT;
        if (a.length() != 1) return Kind.EQUAL_LENGTH_REPLACEMENT;
        if (!"ACGT".contains(a) || !"ACGT".contains(b)) return Kind.SNV_AMBIGUOUS;
        return ("AG".contains(a) == "AG".contains(b)) ? Kind.SNV_TRANSITION : Kind.SNV_TRANSVERSION;
    }

    private static Ledger read(Path path) throws IOException {
        var all = new ArrayList<Edit>();
        var groups = new LinkedHashMap<String,List<Edit>>();
        var owners = new HashMap<String,String>();
        try (var reader = FollowupSupport.textReader(path)) {
            int number = 0;
            for (String line; (line = reader.readLine()) != null;) {
                number++;
                if (line.isBlank()) continue;
                try {
                    String[] fields = line.strip().split("\\s+");
                    if (fields.length != 4) throw new IOException("Expected four whitespace-delimited fields");
                    Side old = side(fields[0], fields[2]), revised = side(fields[1], fields[3]);
                    if (old.allele().isEmpty() && revised.allele().isEmpty()) throw new IOException("Both alleles are empty");
                    String owner = owners.putIfAbsent(revised.scaffold(), old.scaffold());
                    if (owner != null && !owner.equals(old.scaffold())) throw new IOException("Multiple drafts map to " + revised.scaffold());
                    List<Edit> group = groups.computeIfAbsent(old.scaffold(), k -> new ArrayList<>());
                    long offset = 0;
                    if (!group.isEmpty()) {
                        Edit previous = group.get(group.size() - 1);
                        if (!previous.newSide().scaffold().equals(revised.scaffold())) throw new IOException("Polished scaffold changed within " + old.scaffold());
                        if (old.start() < Math.max(previous.oldSide().start() + 1, previous.oldSide().end()))
                            throw new IOException("Overlapping or unordered draft intervals on " + old.scaffold());
                        offset = previous.newSide().end() - previous.oldSide().end();
                    }
                    if (Math.addExact(old.start(), offset) != revised.start()) throw new IOException("Cumulative offset disagrees at " + revised.coordinate());
                    Edit event = new Edit(old, revised, kind(old.allele(), revised.allele()));
                    group.add(event);
                    all.add(event);
                } catch (IOException | ArithmeticException | NumberFormatException ex) {
                    throw new IOException("Pilon changes line " + number + ": " + ex.getMessage(), ex);
                }
            }
        }
        return new Ledger(all, groups);
    }

    private static String metrics(List<Edit> edits) {
        long[] counts = new long[Kind.values().length];
        long oldBases = 0, newBases = 0, oldN = 0, newN = 0;
        for (Edit e : edits) {
            counts[e.kind().ordinal()]++;
            String a = e.oldSide().allele(), b = e.newSide().allele();
            oldBases += a.length(); newBases += b.length();
            oldN += a.chars().filter(c -> c == 'N' || c == 'n').count();
            newN += b.chars().filter(c -> c == 'N' || c == 'n').count();
        }
        StringBuilder s = new StringBuilder(Integer.toString(edits.size()));
        for (long n : counts) s.append('\t').append(n);
        for (long n : new long[]{oldBases, newBases, newBases - oldBases, oldN, newN}) s.append('\t').append(n);
        return s.toString();
    }

    private static void report(Map<String,String> options, Path work, Map<String,Object> manifest, List<String> warnings) throws IOException {
        if (options.containsKey("draft") != options.containsKey("polished"))
            throw new IOException("Supply both --draft and --polished for sequence concordance");
        String policy = options.getOrDefault("unreported", "fail");
        if (!Set.of("fail", "audit").contains(policy)) throw new IOException("Choose --unreported fail or audit");
        boolean audit = policy.equals("audit");
        if (audit && !options.containsKey("draft")) throw new IOException("--unreported audit requires both full FASTAs");
        Path changes = Path.of(FollowupSupport.required(options, "changes"));
        Ledger ledger = read(changes);
        if (options.containsKey("draft")) {
            Path draft = Path.of(options.get("draft")), polished = Path.of(options.get("polished"));
            var checked = PilonFastaCheck.compare(ledger, draft, polished, audit ? work.resolve("unreported-differences.tsv") : null);
            if (audit) {
                manifest.put("unreported_discordant_bases", checked.unreportedBases());
                if (checked.unreportedBases() > 0) warnings.add(checked.unreportedBases()
                        + " discordant base(s) outside the reported edit spans. Review unreported-differences.tsv with both FASTA coordinates.");
            }
            try (var writer = Files.newBufferedWriter(work.resolve("fasta-check.tsv"))) {
                writer.write("draft_id\tpolished_id\tstatus\tdraft_bp\tpolished_bp\tevents\tverified_unchanged_bp\n");
                for (var row : checked.rows()) writer.write(row + "\n");
            }
            if (checked.rows().stream().anyMatch(s -> s.startsWith("NA\t") && s.contains("\toutput_only_novel\t")))
                warnings.add("The polished FASTA also contains Pilon novel contigs. These have no draft interval in the change file.");
            manifest.put("draft_sha256", FollowupSupport.hash(draft));
            manifest.put("polished_sha256", FollowupSupport.hash(polished));
        } else warnings.add("Sequence concordance is unmeasured. Supply --draft and --polished from the same complete round to verify the bases.");
        if (ledger.edits().isEmpty()) warnings.add("The supplied change file records zero edits.");
        try (var writer = Files.newBufferedWriter(work.resolve("events.tsv"))) {
            writer.write("old_coordinate\tnew_coordinate\told_start0\told_end0\tnew_start0\tnew_end0\told_allele\tnew_allele\ttype\tnet_length_bp\n");
            for (Edit e : ledger.edits()) {
                Side a = e.oldSide(), b = e.newSide();
                writer.write(String.join("\t", a.coordinate(), b.coordinate(), Long.toString(a.start()), Long.toString(a.end()),
                        Long.toString(b.start()), Long.toString(b.end()), a.display(), b.display(),
                        e.kind().name().toLowerCase(Locale.ROOT), Long.toString(e.delta())) + "\n");
            }
        }
        try (var writer = Files.newBufferedWriter(work.resolve("scaffolds.tsv"))) {
            writer.write("draft_id\tpolished_id\t" + METRICS + "\n");
            for (var entry : ledger.byDraft().entrySet()) writer.write(entry.getKey() + "\t"
                    + entry.getValue().get(0).newSide().scaffold() + "\t" + metrics(entry.getValue()) + "\n");
        }
        Files.writeString(work.resolve("summary.tsv"), "scaffolds_with_changes\t" + METRICS + "\n"
                + ledger.byDraft().size() + "\t" + metrics(ledger.edits()) + "\n");
        manifest.put("changes_sha256", FollowupSupport.hash(changes));
        manifest.put("change_records", ledger.edits().size());
    }
}
