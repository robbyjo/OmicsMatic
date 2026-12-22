/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.math.BigDecimal;
import java.nio.file.Path;
import java.util.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Exact-allele posterior products for R042. Accumulate without renormalizing shared members. */
final class ClppPanel {
    static final BigDecimal THRESHOLD = new BigDecimal("0.04");
    private final String trait;
    private final Map<String,Map<String,Weight>> metabolic = new TreeMap<>();
    private final Map<String,Stats> signals = new TreeMap<>();
    private final Map<String,StudySet> right = new HashMap<>();
    private final Map<Pair,Score> results = new HashMap<>();
    private final Set<String> studies = new TreeSet<>();
    private long shared;

    ClppPanel(String trait) { this.trait = trait; }

    private record Weight(BigDecimal pip,BigDecimal alpha) {}
    private record Hit(String study,String id,String method,String lead) {}
    private record Pair(String cs,Hit hit) {}
    private record Term(String variant,Weight weight,BigDecimal posterior,boolean in95,boolean in99,
                        BigDecimal product,BigDecimal alphaProduct) {}

    private static final class StudySet {
        final Hit hit;
        final Set<String> members = new HashSet<>();
        StudySet(Hit hit) { this.hit = hit; }
    }

    private static final class Stats {
        int members, pairs, passing;
        BigDecimal maxPip = BigDecimal.ZERO;
    }

    private static final class Score {
        BigDecimal pip = BigDecimal.ZERO, alpha = BigDecimal.ZERO;
        BigDecimal p95 = BigDecimal.ZERO, p99 = BigDecimal.ZERO;
        final List<Term> terms = new ArrayList<>();
        void add(String variant,Weight weight,BigDecimal posterior,boolean in95,boolean in99) {
            BigDecimal product = weight.pip.multiply(posterior);
            BigDecimal conditional = weight.alpha.multiply(posterior);
            pip = pip.add(product);
            alpha = alpha.add(conditional);
            if (in95) p95 = p95.add(product);
            if (in99) p99 = p99.add(product);
            terms.add(new Term(variant,weight,posterior,in95,in99,product,conditional));
        }
    }

    void add(String cs,String variant,BigDecimal pip,BigDecimal alpha) throws IOException {
        var memberships = metabolic.computeIfAbsent(variant,k -> new TreeMap<>());
        if (memberships.putIfAbsent(cs,new Weight(pip,alpha))!=null)
            throw new IOException("Duplicate metabolic member " + variant + " in " + cs);
        Stats s = signals.computeIfAbsent(cs,k -> new Stats());
        s.members++;
        s.maxPip = s.maxPip.max(pip);
    }

    Set<String> variants() { return metabolic.keySet(); }
    Set<String> ids() { return signals.keySet(); }
    Set<String> studies() { return studies; }

    void join(String study,String id,String method,String lead,String variant,
              BigDecimal posterior,boolean in95,boolean in99) throws IOException {
        var hit = new Hit(study,id,method,lead);
        StudySet set = right.computeIfAbsent(id,k -> new StudySet(hit));
        if (!set.hit.equals(hit)) throw new IOException("Inconsistent Open Targets studyLocusId " + id);
        if (!set.members.add(variant)) throw new IOException("Duplicate Open Targets member " + variant + " in " + id);
        if (in95 && !in99) throw new IOException("Inconsistent credible-set flags in " + id);
        studies.add(study);
        for (var left : metabolic.get(variant).entrySet()) {
            var pair = new Pair(left.getKey(),hit);
            results.computeIfAbsent(pair,k -> new Score()).add(variant,left.getValue(),posterior,in95,in99);
            shared++;
        }
    }

    private static boolean passes(BigDecimal score) { return score.compareTo(THRESHOLD)>0; }

    void write(Path dir,Map<String,Object> manifest,List<String> warnings) throws IOException {
        var pairs = new ArrayList<>(results.keySet());
        pairs.sort(Comparator.<Pair,BigDecimal>comparing(k -> results.get(k).pip).reversed()
                .thenComparing(Pair::cs).thenComparing(k -> k.hit.study).thenComparing(k -> k.hit.id));
        int passing = 0, changed = 0, unmatched = 0, overOne = 0;
        try (var rows = output(dir,"pairs.tsv","trait","cs_id","study_id","study_locus_id","method","lead",
                     "shared","clpp","alpha_clpp","clpp95","clpp99","passes","alpha_passes");
             var details = output(dir,"contributions.tsv","cs_id","study_id","study_locus_id","variant","pip",
                     "alpha","posterior","in95","in99","product","alpha_product");
             var sets = output(dir,"signals.tsv","trait","cs_id","members","max_pip","pairs","passing")) {
            for (Pair key : pairs) {
                Score v = results.get(key);
                Hit h = key.hit;
                Stats stats = signals.get(key.cs);
                stats.pairs++;
                if (passes(v.pip)) { stats.passing++; passing++; }
                if (passes(v.pip)!=passes(v.alpha)) changed++;
                if (v.pip.compareTo(BigDecimal.ONE)>0 || v.alpha.compareTo(BigDecimal.ONE)>0) overOne++;
                rows.printRecord(trait,key.cs,h.study,h.id,h.method,h.lead,v.terms.size(),v.pip,v.alpha,
                        v.p95,v.p99,passes(v.pip),passes(v.alpha));
                v.terms.sort(Comparator.comparing(Term::variant));
                for (Term t : v.terms)
                    details.printRecord(key.cs,h.study,h.id,t.variant,t.weight.pip,t.weight.alpha,t.posterior,
                            t.in95,t.in99,t.product,t.alphaProduct);
            }
            for (var item : signals.entrySet()) {
                Stats s = item.getValue();
                if (s.pairs==0) unmatched++;
                sets.printRecord(trait,item.getKey(),s.members,s.maxPip,s.pairs,s.passing);
            }
        }
        manifest.put("trait",trait);
        manifest.put("metabolic_sets",signals.size());
        manifest.put("metabolic_variants",metabolic.size());
        manifest.put("shared_member_pairs",shared);
        manifest.put("overlapping_pairs",pairs.size());
        manifest.put("passing_pairs",passing);
        manifest.put("alpha_changed_calls",changed);
        manifest.put("unmatched_sets",unmatched);
        manifest.put("strict_clpp_cutoff",THRESHOLD.toString());
        if (unmatched>0) warnings.add(unmatched + " metabolic sets have no shared GWAS variant."
                + " Review signals.tsv, input coverage, build and allele order before interpreting absence.");
        if (overOne>0) warnings.add(overOne + " pairs have scores above one. Check input posterior definitions.");
        warnings.add("CLPP uses marginal PIP and all shared GWAS members. The authors' exact join script is"
                + " unavailable. Inspect alpha_clpp, clpp95 and clpp99 separately. " + changed
                + " calls change using component probabilities. Scores use a strict > 0.04 threshold."
                + " Do not interpret CLPP as PP.H4 or as evidence of causation.");
    }
}
