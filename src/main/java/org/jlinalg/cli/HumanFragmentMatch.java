/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedWriter;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Comparator;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.TreeMap;
import org.jlinalg.cli.HumanFragmentCandidates.Candidate;
import org.jlinalg.cli.HumanFragmentScore.Result;

/** Re-rank supplied human peptide candidates on a single run of centroided MS2 spectra. */
final class HumanFragmentMatch {
    private HumanFragmentMatch() {}

    record Settings(double tolerance, boolean ppm, int maxCharge, int top, int minimum, double ratio,
                    double exclude, boolean unique, boolean detail) {
        static Settings parse(Map<String,String> o) {
            if (o.containsKey("da") == o.containsKey("ppm"))
                throw new IllegalArgumentException("Specify exactly one of --da or --ppm for fragment tolerance.");
            boolean ppm = o.containsKey("ppm");
            double tol = FollowupSupport.number(o,ppm ? "ppm" : "da",0);
            double ratio = FollowupSupport.number(o,"min-ratio",0.01);
            double exclude = FollowupSupport.number(o,"exclude-precursor",0);
            int top = FollowupSupport.integer(o,"top-peaks",150,1,1_000_000);
            if (tol <= 0 || tol > (ppm ? 10000 : 1) || ratio < 0 || ratio > 1 || exclude < 0)
                throw new IllegalArgumentException("Check positive tolerance (up to 1 Da or 10000 ppm), "
                        + "relative threshold [0,1] and nonnegative exclusion radius.");
            return new Settings(tol,ppm,FollowupSupport.integer(o,"max-charge",1,1,4),top,
                    FollowupSupport.integer(o,"min-peaks",1,1,top),ratio,exclude,
                    FollowupSupport.bool(o,"unique-only",false),FollowupSupport.bool(o,"details",false));
        }
    }

    private record Peaks(double[] mz, double[] intensity) {}
    private record Scored(Candidate candidate, Result result) {}

    private static Peaks prepare(double[] mz, double[] intensity, double precursor, Settings s) throws IOException {
        var order = new ArrayList<Integer>();
        for (int i = 0; i < mz.length; i++) {
            if (i > 0 && mz[i] <= mz[i-1]) throw new IOException("Require strictly increasing centroid m/z");
            if (intensity[i] == 0 || (s.exclude() > 0 && Math.abs(mz[i] - precursor) <= s.exclude())) continue;
            order.add(i);
        }
        order.sort(Comparator.<Integer>comparingDouble(i -> intensity[i]).reversed().thenComparingDouble(i -> mz[i]));
        int n = Math.min(s.top(), order.size());
        double base = n == 0 ? 1 : intensity[order.get(0)];
        while (n > 0 && intensity[order.get(n-1)] < base*s.ratio()) n--;
        var retained = order.subList(0,n);
        retained.sort(Integer::compareTo);
        double[] mass = new double[n], signal = new double[n];
        for (int i = 0; i < n; i++) {
            int p = retained.get(i);
            mass[i] = mz[p];
            signal[i] = intensity[p] / base * 100;
        }
        return new Peaks(mass,signal);
    }

    private static void count(Map<String,Long> totals, String name, long n) {
        totals.merge(name, n, Long::sum);
    }

    private static void writeGroup(int scan, List<Candidate> candidates, double[] mz, double[] intensity,
                                   Settings s, BufferedWriter output, BufferedWriter detail,
                                   Map<String,Long> totals) throws IOException {
        Candidate first = candidates.get(0);
        for (Candidate c : candidates) if (first.observedMass() != c.observedMass())
            throw new IOException("Inconsistent observed mass within scan and charge at scan " + scan);
        boolean missing = mz == null;
        Peaks peaks = missing ? new Peaks(new double[0],new double[0]) :
                prepare(mz,intensity,first.observedMass()/first.charge()+HumanFragmentCandidates.PROTON,s);
        var results = new ArrayList<Scored>();
        var ranks = new TreeMap<Double,Integer>(Comparator.reverseOrder());
        for (Candidate c : candidates) {
            Result r;
            if (peaks.mz().length < s.minimum()) {
                r = new Result(missing ? "MISSING_SCAN" : "TOO_FEW_PEAKS", Double.NaN,0,0,0,0,List.of());
            } else {
                r = HumanFragmentScore.score(peaks.mz(), peaks.intensity(), HumanFragmentCandidates.ions(c,s.maxCharge()),
                        s.tolerance(), s.ppm(), s.unique());
            }
            if (r.scored()) {
                ranks.merge(r.score(),1,Integer::sum);
                count(totals,"scored",1);
            }
            results.add(new Scored(c,r));
            count(totals,"candidates",1);
            count(totals,"status_" + r.status(),1);
        }
        Map<Double,Integer> rank = new HashMap<>();
        int pos = 1;
        for (var e : ranks.entrySet()) {
            rank.put(e.getKey(),pos);
            pos += e.getValue();
        }
        count(totals,"scan_charges",1);
        if (!ranks.isEmpty()) {
            count(totals,"ranked_groups",1);
            if (ranks.firstEntry().getValue() > 1) count(totals,"tied_leaders",1);
        }
        for (Scored row : results) {
            Candidate c = row.candidate();
            Result r = row.result();
            String id = scan + "\t" + c.charge() + "\t" + c.sourceRow() + "\t" + c.modifications();
            output.write(id + "\t" + c.peptide() + "\t" + c.protein() + "\t" + c.kind() + "\t"
                    + (c.originalRank() == 0 ? "" : c.originalRank()) + "\t" + peaks.mz().length + "\t"
                    + r.status() + "\t" + r.bCount() + "\t" + r.yCount() + "\t" + r.bIntensity() + "\t"
                    + r.yIntensity() + "\t" + r.hits().size() + "\t" + (r.scored() ? r.score() : "") + "\t"
                    + (r.scored() ? rank.get(r.score()) : "") + "\t" + (r.scored() ? ranks.get(r.score()) : "") + "\n");
            for (var h : r.hits()) {
                if (!h.unique()) count(totals,"ambiguous_pairs",1);
                if (detail != null) detail.write(id + "\t" + (h.peakIndex()+1) + "\t" + h.observedMz() + "\t"
                        + h.intensity() + "\t" + h.ion().series() + "\t" + h.ion().ordinal() + "\t" + h.ion().charge()
                        + "\t" + h.ion().mz() + "\t" + h.errorDa() + "\t" + h.errorPpm() + "\t" + h.peakCandidates()
                        + "\t" + h.ionCandidates() + "\t" + h.unique() + "\n");
            }
        }
    }

    private static void writeScan(int scan, List<Candidate> rows, double[] mz, double[] intensity, Settings settings,
                                  BufferedWriter writer, BufferedWriter details, Map<String,Long> totals) throws IOException {
        var byCharge = new TreeMap<Integer,List<Candidate>>();
        for (Candidate c : rows) byCharge.computeIfAbsent(c.charge(), k -> new ArrayList<>()).add(c);
        for (var group : byCharge.values()) writeGroup(scan, group, mz, intensity, settings, writer, details, totals);
    }

    static void run(Path spectra, Map<Integer,List<Candidate>> candidates, Settings settings, Path stage,
                    Map<String,Long> totals, List<String> warnings) throws IOException {
        for (String k : List.of("scan_charges","candidates","scored","tied_leaders","ranked_groups",
                "ambiguous_pairs","missing_scans","spectra")) totals.put(k,0L);
        warnings.add("Only supplied candidates compete within each scan and charge. Peaks use a base of 100 after "
                + "precursor masking. No recalibration, isotope or neutral loss removal, shifted-ion localization or FDR.");
        try (var writer = Files.newBufferedWriter(stage.resolve("matches.tsv"));
             var detail = settings.detail() ? Files.newBufferedWriter(stage.resolve("pairs.tsv")) : null) {
            String id = "scannum\tcharge\tsource_row\tmodification_info\t";
            writer.write(id + "peptide\tprotein\tclass\tsource_rank\tpeaks\tstatus\tb_count\ty_count\tb_intensity"
                    + "\ty_intensity\tpairs\thyperscore\trank\ttie_size\n");
            if (detail != null) detail.write(id + "peak\tobserved_mz\tintensity\tseries\tordinal\tion_charge"
                    + "\ttheoretical_mz\terror_da\terror_ppm\tions_per_peak\tpeaks_per_ion\tunique\n");
            var pending = new TreeMap<>(candidates);
            HumanMzml.read(spectra, candidates.keySet(), (scan,mz,intensity) -> {
                var group = pending.remove(scan);
                if (group == null) throw new IOException("Unexpected or repeated scan " + scan);
                count(totals, "spectra", 1);
                writeScan(scan,group,mz,intensity,settings,writer,detail,totals);
            });
            for (var e : pending.entrySet()) writeScan(e.getKey(),e.getValue(),null,null,settings,writer,detail,totals);
            totals.put("missing_scans",(long)pending.size());
        }
        if (totals.get("ambiguous_pairs") > 0) warnings.add("Ambiguous matches. Use --details true to inspect pairs. "
                + (settings.unique() ? "Only isolated pairs were scored." : "Strict mode withholds the affected scores."));
        if (totals.get("tied_leaders") > 0) warnings.add("Tied leaders remain tied. Review all rows at rank 1.");
        if (totals.get("scored") < totals.get("candidates"))
            warnings.add("Some candidates have no score. Review status and the number of retained peaks in matches.tsv.");
    }
}
