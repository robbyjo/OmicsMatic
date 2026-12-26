/* Copyright (C) 2026 JLinAlg contributors
 * SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.math.*;
import java.nio.file.Path;
import java.util.*;
import java.util.regex.Pattern;

import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.*;

/** Independent PEP-ranked sensitivity curves on retained MaxQuant exports. */
final class PeptideFdr {
    private PeptideFdr() {}

    private static final Pattern PROB = Pattern.compile("[+]?(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[eE][+-]?[0-9]+)?");
    private static final Pattern SEQUENCE = Pattern.compile("[A-Z]+");
    private static final MathContext DISPLAY = new MathContext(17, RoundingMode.HALF_EVEN);

    private static BigDecimal probability(String s, String name) throws IOException {
        try {
            if (s.length() <= 96 && PROB.matcher(s).matches()) {
                var x = new BigDecimal(s);
                if (x.scale() >= -1000 && x.scale() <= 1000 && x.compareTo(BigDecimal.ONE)<=0)
                    return x.stripTrailingZeros();
            }
        } catch (NumberFormatException ignored) { }
        throw new IOException("Supply " + name + " as a decimal between 0 and 1 with scale at most 1000");
    }

    private static boolean flag(MaxQuantTable data, String name) throws IOException {
        String s = data.get(name);
        data.require(s.isEmpty() || s.equals("+"),"Expected + or empty " + name);
        return !s.isEmpty();
    }

    private record Observation(int id, int peptide, BigDecimal pep, boolean decoy, boolean contaminant,
                               Scan scan) {}
    private record Scan(String raw, int number) {}

    private static final class Links {
        final String sequence;
        final Observation peptide;
        final int count, best;
        BigDecimal bestPep, minimum;

        Links(MaxQuantTable table, Observation row, String sequence, Map<Integer,Links> pending) throws IOException {
            this.sequence=sequence;
            peptide=row;
            int[] ids=table.ids("MS/MS IDs");
            count=table.id("MS/MS Count");
            table.require(count==ids.length,"MS/MS Count must match MS/MS IDs");
            if (count==0) {
                table.require(table.get("Best MS/MS").isEmpty(),"Unlinked peptide has a Best MS/MS");
                best=-1;
                return;
            }
            best=table.id("Best MS/MS");
            boolean found=false;
            for (int id:ids) {
                if (best==id) found=true;
                table.require(pending.putIfAbsent(id,this)==null,"A spectrum-match ID belongs to several peptides");
            }
            table.require(found,"Best MS/MS must occur among MS/MS IDs");
        }

        void observe(int id, BigDecimal pep) {
            if (best==id) bestPep=pep;
            minimum=minimum==null ? pep : minimum.min(pep);
        }
    }

    static void run(Path dir, Map<String,String> opts, Map<String,Object> meta, List<String> warnings)
            throws IOException {
        var fdr = probability(opts.getOrDefault("fdr","0.01"),"--fdr");
        boolean include = switch (opts.getOrDefault("contaminants","include")) {
            case "include" -> true;
            case "exclude" -> false;
            default -> throw new IOException("Use --contaminants include or exclude");
        };
        Pin source = input(opts,"input");
        Pin spectra = opts.containsKey("msms") ? input(opts,"msms") : null;
        var peptides = new ArrayList<Observation>();
        var psms = new ArrayList<Observation>();
        var links = new ArrayList<Links>();
        var pending = new HashMap<Integer,Links>();
        var scans = new HashMap<Scan,Integer>();
        var ids = new HashSet<Integer>();
        var sequences = new HashSet<String>();
        try (var t = new MaxQuantTable(source.path())) {
            t.need("id","Sequence","PEP","Reverse","Potential contaminant");
            if (spectra!=null) t.need("MS/MS IDs","MS/MS Count","Best MS/MS");
            while (t.next()) {
                int id=t.id("id");
                t.require(ids.add(id),"Duplicate peptide id");
                String seq=t.token("Sequence");
                t.require(SEQUENCE.matcher(seq).matches() && sequences.add(seq),
                        "Expected one row per distinct uppercase unmodified sequence");
                var peptide = new Observation(id,id,probability(t.get("PEP"),"PEP for peptide " + id),
                        flag(t,"Reverse"),flag(t,"Potential contaminant"),null);
                peptides.add(peptide);
                if (spectra!=null) links.add(new Links(t,peptide,seq,pending));
            }
        }
        meta.put("peptides_sha256",source.sha256());
        meta.put("contaminants_in_curves",include);
        meta.put("fdr_threshold",fdr.toString());
        warnings.add("EXPORTED ROWS ONLY. The licensed search was skipped. These checks cannot recover rejected candidates or verify original identification, site or protein FDR.");
        warnings.add("ASSUMPTIONS. Check PEP calibration at each level, competition and equal target and decoy search spaces. Use these results only as sensitivity checks on the supplied population.");
        if (spectra!=null) {
            try (var t = new MaxQuantTable(spectra.path())) {
                t.need("id","Peptide ID","Sequence","PEP","Reverse","Raw file","Scan number");
                while (t.next()) {
                    int id=t.id("id");
                    Links l=pending.remove(id);
                    t.require(l!=null,"Unlinked or duplicate MS/MS id");
                    t.require(t.id("Peptide ID")==l.peptide.id && t.get("Sequence").equals(l.sequence),
                            "Mismatched Peptide ID or Sequence");
                    t.require(flag(t,"Reverse")==l.peptide.decoy,"Conflicting Reverse flags");
                    var pep=probability(t.get("PEP"),"PEP for spectrum match " + id);
                    var scan=new Scan(t.token("Raw file"),t.id("Scan number"));
                    scans.merge(scan,1,Integer::sum);
                    psms.add(new Observation(id,l.peptide.id,pep,l.peptide.decoy,l.peptide.contaminant,scan));
                    l.observe(id,pep);
                }
            }
            if (!pending.isEmpty()) throw new IOException("Missing " + pending.size() + " linked MS/MS records");
            meta.put("msms_sha256",spectra.sha256());
            meta.put("distinct_raw_scans",scans.size());
            long repeats=scans.values().stream().filter(v -> v>1).count();
            meta.put("repeated_raw_scans",repeats);
            if (repeats>0)
                warnings.add("REPEATED SCANS. " + repeats + " raw file and scan keys have multiple hits. All matches retained. Check competition before interpreting the pooled PSM curve.");
            warnings.add("PSM LEVEL. Matches are pooled across raw files and inherit peptide contaminant flags. Check score comparability. A peptide and a spectrum match are different statistical units.");
            writeLinks(dir,links,meta,warnings);
        } else {
            warnings.add("PEPTIDE LEVEL ONLY. To check linked PSMs supply --msms from the same search.");
        }
        try (var curves = output(dir,"curves.tsv","level","pep","tie_targets","tie_decoys","targets","decoys",
                    "mean_pep","decoy_rate","plus_one_rate","decoy_q","plus_one_q","mean_pass","decoy_pass","plus_one_pass");
             var summary = output(dir,"summary.tsv","level","rows","contaminants","targets","decoys","blocks",
                     "zero_pep","reportable_targets","mean_pass","decoy_pass","plus_one_pass")) {
            analyze("PEPTIDE",peptides,dir,fdr,include,scans,curves,summary,warnings);
            if (spectra!=null) analyze("PSM",psms,dir,fdr,include,scans,curves,summary,warnings);
        }
        source.check();
        if (spectra!=null) spectra.check();
    }

    private static void writeLinks(Path dir, List<Links> links, Map<String,Object> meta, List<String> warnings)
            throws IOException {
        int missing=0, different=0, higher=0;
        try (var out=output(dir,"links.tsv","peptide_id","pep","linked_psms","best_msms","best_pep","minimum_pep",
                "equals_best","best_is_minimum","status")) {
            for (var l : links) {
                Observation row=l.peptide;
                if (l.count==0) {
                    out.printRecord(row.id,row.pep,0,"","","","","","NO_LINKED_PSM");
                    missing++;
                    continue;
                }
                boolean equal=row.pep.compareTo(l.bestPep)==0;
                boolean minimum=l.bestPep.compareTo(l.minimum)==0;
                if (!equal) different++;
                if (!minimum) higher++;
                out.printRecord(row.id,row.pep,l.count,l.best,l.bestPep,l.minimum,equal ? 1 : 0,minimum ? 1 : 0,
                        equal && minimum ? "AGREE" : "REVIEW");
            }
        }
        meta.put("unlinked_peptides",missing);
        meta.put("pep_differs_from_best",different);
        meta.put("best_above_minimum",higher);
        if (missing>0) warnings.add("NO LINKED PSM. " + missing + " peptides have no linked spectra. Their supplied PEPs remain in the peptide analysis. Check links.tsv.");
        if (different+higher>0) warnings.add("REVIEW LINKS. " + different + " peptide PEPs differ from Best MS/MS and " + higher
                + " best matches exceed the minimum linked PEP. Review links.tsv. All exported PEPs were preserved.");
    }

    /** Positive denominator. Compare integer ratios before any display rounding. */
    private record Rate(long n, long d) {
        private static final Rate ONE = new Rate(1,1);
        Rate min(Rate r) { return n*r.d <= r.n*d ? this : r; }
        boolean passes(BigDecimal limit) {
            return BigDecimal.valueOf(n).compareTo(limit.multiply(BigDecimal.valueOf(d)))<=0;
        }
        @Override public String toString() {
            return BigDecimal.valueOf(n).divide(BigDecimal.valueOf(d),DISPLAY).toString();
        }
    }

    private static final class Block {
        int positive, negative, targets, decoys;
        BigDecimal mean;
        Rate raw, corrected, q, qPlus;
        String meanPass="", decoyPass="", plusPass="";

        void finish(BigDecimal sum, BigDecimal fdr, boolean hasDecoys, Rate minimum, Rate plusMinimum) {
            if (targets==0) return;
            BigDecimal count=BigDecimal.valueOf(targets);
            mean=sum.divide(count,DISPLAY);
            meanPass=sum.compareTo(fdr.multiply(count))<=0 ? "1" : "0";
            if (!hasDecoys) return;
            raw=new Rate(decoys,targets);
            corrected=new Rate(decoys+1L,targets);
            q=minimum.min(raw);
            qPlus=plusMinimum.min(corrected);
            decoyPass=q.passes(fdr) ? "1" : "0";
            plusPass=qPlus.passes(fdr) ? "1" : "0";
        }
    }

    private static void analyze(String level, List<Observation> rows, Path dir, BigDecimal fdr, boolean include,
                                Map<Scan,Integer> scans, TableWriter curves, TableWriter summary,
                                List<String> warnings) throws IOException {
        var byPep = new TreeMap<BigDecimal,Block>();
        int contaminants=0, zero=0;
        for (Observation row : rows) {
            if (row.contaminant) {
                contaminants++;
                if (!include) continue;
            }
            if (row.pep.signum()==0) zero++;
            var b=byPep.computeIfAbsent(row.pep,k -> new Block());
            if (row.decoy) b.negative++;
            else b.positive++;
        }

        int targets=0, decoys=0;
        BigDecimal sum=BigDecimal.ZERO;
        for (var entry : byPep.entrySet()) {
            Block b=entry.getValue();
            targets+=b.positive;
            decoys+=b.negative;
            b.targets=targets;
            b.decoys=decoys;
            sum=sum.add(entry.getKey().multiply(BigDecimal.valueOf(b.positive)));
        }
        if (targets==0) throw new IOException("No forward " + level + " records after contaminant handling");
        if (decoys==0) warnings.add("NO DECOYS at " + level + " level. Decoy estimates withheld. Supply an export retaining decoys.");
        if (zero>0) warnings.add("ZERO PEP. Preserved " + zero + " reported zeros at " + level + " level. Check reporting precision.");
        if (contaminants>0) warnings.add("CONTAMINANTS. " + contaminants + " " + level + " records "
                + (include ? "included in curves" : "excluded from curves") + " and withheld from reportable totals.");

        // Walk backwards once per distinct PEP. Remove the complete tie only after evaluating it.
        Rate minimum=Rate.ONE, plusMinimum=Rate.ONE;
        for (var entry : byPep.descendingMap().entrySet()) {
            Block b=entry.getValue();
            b.finish(sum,fdr,decoys>0,minimum,plusMinimum);
            if (b.q!=null) {
                minimum=b.q;
                plusMinimum=b.qPlus;
            }
            sum=sum.subtract(entry.getKey().multiply(BigDecimal.valueOf(b.positive)));
        }
        for (var entry : byPep.entrySet()) {
            Block b=entry.getValue();
            curves.printRecord(level,entry.getKey(),b.positive,b.negative,b.targets,b.decoys,b.mean,b.raw,b.corrected,
                    b.q,b.qPlus,b.meanPass,b.decoyPass,b.plusPass);
        }

        int reportable=0, meanPass=0, decoyPass=0, plusPass=0;
        String file=level.equals("PEPTIDE") ? "peptides.tsv" : "psms.tsv";
        try (var out=output(dir,file,"id","peptide_id","pep","reverse","contaminant","in_curve","scan_multiplicity",
                "mean_pass","decoy_pass","plus_one_pass")) {
            for (Observation row : rows) {
                boolean eligible=!row.contaminant && !row.decoy;
                Block b=byPep.get(row.pep);
                if (eligible) {
                    reportable++;
                    if (b.meanPass.equals("1")) meanPass++;
                    if (b.decoyPass.equals("1")) decoyPass++;
                    if (b.plusPass.equals("1")) plusPass++;
                }
                out.printRecord(row.id,row.peptide,row.pep,row.decoy ? 1 : 0,row.contaminant ? 1 : 0,
                        include || !row.contaminant ? 1 : 0,row.scan==null ? "" : scans.get(row.scan),
                        eligible ? b.meanPass : "",eligible ? b.decoyPass : "",eligible ? b.plusPass : "");
            }
        }
        summary.printRecord(level,rows.size(),contaminants,targets,decoys,byPep.size(),zero,reportable,
                meanPass,decoys==0 ? "" : decoyPass,decoys==0 ? "" : plusPass);
    }
}
