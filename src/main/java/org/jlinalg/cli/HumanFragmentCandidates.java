/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.regex.Pattern;
import org.jlinalg.cli.HumanFragmentScore.Ion;

/** One human run. Modification positions refer to the reported peptide, starting at one. */
final class HumanFragmentCandidates {
    static final double PROTON = 1.0072764666;
    private static final Pattern SITE = Pattern.compile("([1-9][0-9]*)([A-Z])\\(([+-]?[0-9]+(?:\\.[0-9]+)?)\\)");
    private static final Pattern SPEC = Pattern.compile("(?:.+\\.)?([0-9]+)\\.\\1\\.([0-9]+)");
    private static final int LIMIT = 2_000_000;
    private final Map<Integer,List<Candidate>> scans = new HashMap<>();
    private int count;

    record Candidate(int sourceRow, int originalRank, int charge, double observedMass, String peptide,
                     String modifications, String protein, String kind, int origin) {}
    private record Query(int scan, int charge, double mass, int targets, int decoys) {}
    private record Key(int scan, int charge, int rank) {}

    private void add(int scan, Candidate c) throws IOException {
        if (++count > LIMIT) throw new IOException("More than two million localized candidates. Split by scan.");
        scans.computeIfAbsent(scan, ignored -> new ArrayList<>()).add(c);
    }

    private static void check(boolean valid, String message) {
        if (!valid) throw new IllegalArgumentException(message);
    }

    private static double residue(char aa) {
        long micro = HumanPrecursorSearch.residue(aa);
        check(micro > 0, "Ambiguous amino acid. Supply a resolved sequence.");
        // Explicit modifications below include any carbamidomethyl group.
        return (micro - (aa == 'C' ? 57_021460L : 0)) / 1e6;
    }

    static List<Ion> ions(Candidate c, int maxCharge) {
        String peptide = c.peptide();
        int n = peptide.length();
        check(n >= 2 && n <= 200, "Expected peptide length 2..200");
        double[] residues = new double[n];
        for (int i = 0; i < n; i++) residues[i] = residue(peptide.charAt(i));
        double nTerm = 0;
        if (!c.modifications().isEmpty()) {
            var seen = new HashSet<Integer>();
            for (String token : c.modifications().split(",\\s*", -1)) {
                if (token.equals("N-acetyl")) {
                    check(seen.add(-1), "Repeated N-terminal shift");
                    nTerm = HumanPrecursorSearch.AC / 1e6;
                    continue;
                }
                var match = SITE.matcher(token);
                check(match.matches(), "Expected localized modification such as 3C(57.02146)");
                int site = Integer.parseInt(match.group(1)) - 1;
                check(site < n && peptide.charAt(site) == match.group(2).charAt(0) && seen.add(site),
                        "Residue mismatch or repeated site in modification_info");
                double shift = Double.parseDouble(match.group(3));
                check(Double.isFinite(shift) && Math.abs(shift) <= 10000 && residues[site] + shift > 0,
                        "Invalid residue mass shift");
                residues[site] += shift;
            }
        }
        var ions = new ArrayList<Ion>();
        int charges = Math.min(Math.max(1,c.charge() - 1), maxCharge);
        double b = nTerm, y = HumanPrecursorSearch.WATER / 1e6;
        for (int i = 1; i < n; i++) {
            b += residues[i - 1];
            y += residues[n - i];
            for (int z = 1; z <= charges; z++) {
                ions.add(new Ion('b', i, z, b / z + PROTON));
                ions.add(new Ion('y', i, z, y / z + PROTON));
            }
        }
        return ions;
    }

    static Map<Integer,List<Candidate>> direct(Path input) throws IOException {
        var out = new HumanFragmentCandidates();
        var keys = new HashSet<Key>();
        try (var t = new MaxQuantTable(input)) {
            t.need("scannum", "precursor_neutral_mass", "charge", "hit_rank", "peptide", "modification_info");
            int row = 0;
            while (t.next()) {
                int scan = t.id("scannum"), charge = t.id("charge"), rank = t.id("hit_rank");
                double mass = t.number("precursor_neutral_mass");
                t.require(scan > 0 && charge > 0 && charge <= 99 && rank > 0 && mass > 0, "Invalid scan, charge, rank or mass");
                t.require(keys.add(new Key(scan,charge,rank)), "Repeated scan, charge and rank");
                Candidate c = new Candidate(++row, rank, charge, mass, t.token("peptide"), t.get("modification_info"), "", "", 0);
                // Validate even when the spectrum is missing.
                ions(c, 1);
                out.add(scan,c);
            }
        }
        return out.scans;
    }

    private static int scan(String value, int charge, HashSet<String> runs) {
        if (value.matches("[0-9]+")) {
            runs.add("numeric");
            return Integer.parseInt(value);
        }
        var m = SPEC.matcher(value);
        check(m.matches() && Integer.parseInt(m.group(2)) == charge,
                "Use a numeric spectrum or one run with run.scan.scan.charge in matches.tsv");
        runs.add("dotted:" + value.substring(0, m.start(1)));
        return Integer.parseInt(m.group(1));
    }

    static Map<Integer,List<Candidate>> precursor(Path directory) throws IOException {
        var inputs = new HashMap<Integer,Query>();
        var unique = new HashSet<String>();
        var runs = new HashSet<String>();
        try (var t = new MaxQuantTable(directory.resolve("matches.tsv"))) {
            t.need("index", "spectrum", "charge", "observed_mass", "target_candidates", "decoy_candidates");
            while (t.next()) {
                int z = t.id("charge");
                int scan = scan(t.token("spectrum"), z, runs);
                t.require(runs.size() == 1, "Mixed spectrum runs or ID formats. Supply one run and one ID format.");
                double mass = t.number("observed_mass");
                int targets = t.id("target_candidates"), decoys = t.id("decoy_candidates");
                t.require(z > 0 && z <= 99 && scan > 0 && mass > 0 && unique.add(scan + "/" + z),
                        "Invalid or repeated spectrum and charge");
                t.require(inputs.put(t.id("index"), new Query(scan, z, mass, targets, decoys)) == null, "Duplicate query index");
            }
        }
        var out = new HumanFragmentCandidates();
        var counts = new HashMap<Integer,int[]>();
        try (var t = new MaxQuantTable(directory.resolve("candidates.tsv"))) {
            t.need("index", "protein", "start", "end", "peptide", "oxidations", "acetyl", "localizations", "class");
            int row = 0;
            while (t.next()) {
                row++;
                int index = t.id("index");
                Query q = inputs.get(index);
                t.require(q != null, "Unrecognized query index");
                String sequence = t.token("peptide"), type = t.token("class");
                int len = sequence.length(), start = t.id("start");
                t.require(len >= 2 && len <= 200 && start > 0 && t.id("end") - start == len - 1, "Invalid peptide interval");
                t.require(type.equals("TARGET") || type.equals("DECOY"), "Expected TARGET or DECOY");
                counts.computeIfAbsent(index, key -> new int[2])[type.equals("TARGET") ? 0 : 1]++;
                int ox = t.id("oxidations"), ac = t.id("acetyl");
                t.require(ac <= 1 && ox <= len, "Invalid composition");
                var sites = new ArrayList<Integer>();
                var mods = new ArrayList<String>();
                if (ac == 1) mods.add("N-acetyl");
                for (int i = 0; i < len; i++) {
                    char aa = sequence.charAt(i);
                    residue(aa);
                    if (aa == 'M') sites.add(i + 1);
                    if (aa == 'C') mods.add((i + 1) + "C(57.02146)");
                }
                t.require(ox <= sites.size(), "Too few methionines");
                int before = out.count;
                var c = new Candidate(row, 0, q.charge(), q.mass(), sequence, "", t.token("protein"), type, index);
                out.expand(q.scan(), c, sites, mods, ox, 0);
                t.require(out.count - before == t.id("localizations"), "Oxidation multiplicity differs from localizations");
            }
        }
        for (var entry : inputs.entrySet()) {
            int[] n = counts.getOrDefault(entry.getKey(), new int[2]);
            check(n[0] == entry.getValue().targets() && n[1] == entry.getValue().decoys(),
                    "Candidate count disagrees with matches.tsv. Supply the original complete pair.");
        }
        return out.scans;
    }

    private void expand(int scan, Candidate c, List<Integer> sites, List<String> mods, int left, int start)
            throws IOException {
        if (left == 0) {
            add(scan,new Candidate(c.sourceRow(),0,c.charge(),c.observedMass(),c.peptide(),
                    String.join(", ",mods),c.protein(),c.kind(),c.origin()));
            return;
        }
        for (int i = start; i <= sites.size() - left; i++) {
            mods.add(sites.get(i) + "M(15.9949)");
            expand(scan, c, sites, mods, left-1, i+1);
            mods.remove(mods.size()-1);
        }
    }
}
