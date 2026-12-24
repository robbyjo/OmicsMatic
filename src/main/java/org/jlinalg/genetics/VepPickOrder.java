/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.genetics;

import java.util.*;

/** Ensembl VEP overlap selection. See docs/literature/vep-pick.md for release sources. */
public final class VepPickOrder {
    private static final List<String> EARLY = List.of("canonical","appris","tsl","biotype",
            "ccds","rank","length","ensembl","refseq");
    private static final Set<String> NEW_SPLICE = Set.of("splice_donor_5th_base_variant",
            "splice_donor_region_variant","splice_polypyrimidine_tract_variant");

    // Consecutive ranks in Ensembl Variation API 111 and 115.
    private static final Map<String,Integer> MODERN = modernRanks();
    private static Map<String,Integer> modernRanks() {
        String[] terms = """
                transcript_ablation splice_acceptor_variant splice_donor_variant stop_gained
                frameshift_variant stop_lost start_lost transcript_amplification feature_elongation
                feature_truncation inframe_insertion inframe_deletion missense_variant protein_altering_variant
                splice_donor_5th_base_variant splice_region_variant splice_donor_region_variant
                splice_polypyrimidine_tract_variant incomplete_terminal_codon_variant start_retained_variant
                stop_retained_variant synonymous_variant coding_sequence_variant mature_miRNA_variant
                5_prime_UTR_variant 3_prime_UTR_variant non_coding_transcript_exon_variant intron_variant
                NMD_transcript_variant non_coding_transcript_variant coding_transcript_variant
                upstream_gene_variant downstream_gene_variant TFBS_ablation TFBS_amplification
                TF_binding_site_variant regulatory_region_ablation regulatory_region_amplification
                regulatory_region_variant intergenic_variant sequence_variant
                """.strip().split("\\s+");
        var ranks = new HashMap<String,Integer>();
        for (int i=0; i<terms.length; i++) ranks.put(terms[i],i+1);
        return Map.copyOf(ranks);
    }

    private final int release;
    private final List<String> criteria;

    /** A null override requests the release default. An explicit order replaces it. */
    public VepPickOrder(int release, String override) {
        this.release = release;
        var order = new ArrayList<>(EARLY);
        switch (release) {
            case 87 -> { }
            case 101,105,106,107,108 -> order.add("mane");
            case 109,111,115 -> order.addAll(0,List.of("mane_select","mane_plus_clinical"));
            default -> throw new IllegalArgumentException("Choose VEP release 87, 101, 105, 106, 107, 108, 109, 111 or 115");
        }
        criteria = override == null ? List.copyOf(order) : List.of(override.split(",",-1));
        if (new HashSet<>(criteria).size()!=criteria.size() || !order.containsAll(criteria))
            throw new IllegalArgumentException("Use distinct --pick-order terms from " + String.join(",",order));
    }

    public int release() { return release; }
    public List<String> criteria() { return criteria; }

    /** Lowest release-specific rank among the SO terms in a compound annotation. */
    public int rank(String consequences) {
        int minimum = Integer.MAX_VALUE;
        for (var term : consequences.split("&",-1)) {
            Integer value = null;
            if (release >= 111) value = MODERN.get(term);
            else if (!(release <= 101 && NEW_SPLICE.contains(term))
                    && !(release == 87 && ("start_retained_variant".equals(term) || "sequence_variant".equals(term)))) {
                var info = VepConsequences105.terms().get(term);
                if (info != null) value = info.rank();
            }
            if (value == null)
                throw new IllegalArgumentException("Unknown VEP " + release + " consequence '" + term + "'. Check the annotation release");
            minimum = Math.min(value,minimum);
        }
        return minimum;
    }

    /** Missing evidence required to resolve a tie differs from an explicitly empty tag. */
    public static final class MissingEvidence extends IllegalArgumentException {
        private static final long serialVersionUID = 1L;
        MissingEvidence(String message) { super(message); }
    }

    /** Length is translatable nucleotides or spliced length if untranslated. Zero means unknown. */
    public record Candidate(Map<String,String> fields, int length, String source) {
        public Candidate {
            if (length < 0) throw new IllegalArgumentException("Negative VEP pick length");
            fields = Map.copyOf(fields);
            Objects.requireNonNull(source);
        }
        private String field(String name) {
            String value = fields.get(name);
            if (value == null) throw new MissingEvidence("Supply " + name + " in the full VEP CSQ for " + fields.get("Feature"));
            return value;
        }

        private int presence(String name) {
            String s = field(name);
            return s.isEmpty() || s.equals("-") || s.equals(".") ? 1 : 0;
        }

        private int grade(String name) {
            String s = field(name);
            if (presence(name)==1) return 100;
            if (name.equals("TSL")) {
                if (s.matches("[1-5]")) return Integer.parseInt(s);
            } else {
                if (s.matches("(P|principal)[1-5]")) return s.charAt(s.length()-1)-'0';
                if (s.matches("(A|alternative)[12]")) return 10+s.charAt(s.length()-1)-'0';
            }
            throw new IllegalArgumentException("Invalid " + name + " grade '" + s + "' on " + fields.get("Feature"));
        }

        private int score(String key, VepPickOrder picker) {
            if (key.equals("rank")) return picker.rank(field("Consequence"));
            if (!"Transcript".equals(field("Feature_type"))) return switch (key) {
                case "length" -> 0;
                case "appris","tsl" -> 100;
                default -> 1;
            };
            return switch (key) {
                case "canonical" -> switch (field("CANONICAL")) {
                    case "YES" -> 0;
                    case "", "-", "." -> 1;
                    default -> throw new IllegalArgumentException("Expected YES or empty CANONICAL for " + field("Feature"));
                };
                case "mane","mane_select" -> presence("MANE_SELECT");
                case "mane_plus_clinical" -> presence("MANE_PLUS_CLINICAL");
                case "appris" -> grade("APPRIS");
                case "tsl" -> grade("TSL");
                case "biotype" -> {
                    if (presence("BIOTYPE")==1) throw new MissingEvidence("Supply BIOTYPE for " + field("Feature"));
                    yield field("BIOTYPE").equals("protein_coding") ? 0 : 1;
                }
                case "ccds" -> presence("CCDS");
                case "length" -> {
                    if (length == 0) throw new MissingEvidence("Supply PICK_LENGTH or --lengths for " + field("Feature"));
                    yield -length;
                }
                case "ensembl","refseq" -> {
                    if (source.isEmpty() && !fields.containsKey("SOURCE"))
                        throw new MissingEvidence("Supply SOURCE or --cache-source for " + field("Feature"));
                    yield key.equalsIgnoreCase(source) ? 0 : 1;
                }
                default -> throw new IllegalArgumentException("Unknown criterion " + key);
            };
        }
    }

    /** Winner is a zero-based index. Criterion records the elimination or final selection step. */
    public record Decision(boolean selected, int winner, String criterion, int ties) { }

    public List<Decision> select(List<Candidate> candidates) {
        int size = candidates.size();
        if (size == 0) return List.of();
        String[] loss = new String[size];
        int[] scores = new int[size];
        int remaining = size;
        String last = "ONLY";
        // A later comparison must not demand evidence from an overlap that already lost.
        for (String key : criteria) {
            if (remaining == 1) break;
            int best = Integer.MAX_VALUE;
            for (int i=0;i<size;i++) {
                if (loss[i]!=null) continue;
                scores[i] = candidates.get(i).score(key,this);
                best = Math.min(best,scores[i]);
            }
            for (int i=0;i<size;i++) {
                if (loss[i]==null && scores[i]!=best) {
                    loss[i] = key;
                    remaining--;
                }
            }
            last = key;
        }
        int winner = 0;
        while (loss[winner]!=null) winner++;
        var decisions = new ArrayList<Decision>(size);
        for (int i=0; i<size; i++) {
            String reason = loss[i]!=null ? loss[i] : remaining>1 ? "INPUT_ORDER" : last;
            decisions.add(new Decision(i==winner,winner,reason,remaining));
        }
        return List.copyOf(decisions);
    }
}
