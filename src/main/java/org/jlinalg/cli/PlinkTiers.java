/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.math.BigDecimal;
import java.util.*;

import static org.jlinalg.cli.FollowupSupport.required;
import static org.jlinalg.cli.PlinkLeads.*;

/** Two disjoint significance tiers, each clumped with a fresh assignment set. */
final class PlinkTiers {
    record Policy(BigDecimal primary, int radius, boolean members, boolean supportedOnly) {}
    private record Anchor(Hit index, Hit marker) {}
    private final Policy policy;
    private final VariantScoreAnalysis.TableWriter signals, held;
    private int occupied, boundary, fixed, noCalls, primary, secondary, supported;

    static Policy policy(Map<String,String> opts, Plan plan) throws IOException {
        if (Collections.disjoint(opts.keySet(),
                List.of("primary-cutoff","prior-bp","prior-basis","prior-include"))) return null;
        if (plan.limit() == null || !plan.strict() || plan.cutoffs().isEmpty() || plan.pooled())
            throw new IOException("For two tiers use --scope trait, --cutoff, --boundary strict and an LD panel");
        if (plan.lead() >= 0 || plan.merge() >= 0)
            throw new IOException("Two-stage clumping requires unsuppressed variants and unmerged LD groups");
        BigDecimal primary = order(required(opts,"primary-cutoff"),plan.metric());
        if (primary.compareTo(plan.limit()) >= 0)
            throw new IOException("--primary-cutoff must be more significant than --cutoff in the selected metric");
        int radius = distance(opts,"prior-bp",-1);
        if (radius < 0) throw new IOException("Specify --prior-bp for the inclusive prior region radius");
        boolean members = choice(opts,"prior-basis",null,"index","members").equals("members");
        boolean supportedOnly = choice(opts,"prior-include",null,"all","supported").equals("supported");
        return new Policy(primary,radius,members,supportedOnly);
    }

    PlinkTiers(Policy policy, VariantScoreAnalysis.TableWriter signals, VariantScoreAnalysis.TableWriter held) {
        this.policy = policy;
        this.signals = signals;
        this.held = held;
    }

    // The closest prior anchor explains a hold. Ties go to the stronger
    // index, then the earlier input row. The anchor need not be the index.
    private static final Comparator<Anchor> PRIORITY = Comparator
            .comparing((Anchor a) -> a.index.order()).thenComparingLong(a -> a.index.line())
            .thenComparingLong(a -> a.marker.line());

    private static Anchor nearest(TreeMap<Integer,Anchor> occupied, int pos) {
        var left = occupied.floorEntry(pos);
        var right = occupied.ceilingEntry(pos);
        if (left == null) return right == null ? null : right.getValue();
        if (right == null) return left.getValue();
        int delta = Integer.compare(pos-left.getKey(), right.getKey()-pos);
        if (delta == 0) delta = PRIORITY.compare(left.getValue(),right.getValue());
        return delta <= 0 ? left.getValue() : right.getValue();
    }

    /** Called for one trait, chromosome and r² threshold at a time. */
    void clump(Pass pass, List<Hit> rows, List<Block> blocks) throws IOException {
        int end = 0;
        while (end < rows.size() && rows.get(end).order().compareTo(policy.primary) < 0) end++;
        pass.clump(rows.subList(0,end),blocks);
        var prior = new TreeMap<Integer,Anchor>();
        for (Block block : blocks) {
            if (policy.supportedOnly && block.members().size() == 1) continue;
            for (Member member : block.members()) {
                Hit marker = member.hit();
                if (policy.members || marker == block.lead()) {
                    prior.merge(marker.pos(),new Anchor(block.lead(),marker),
                            (a,b) -> PRIORITY.compare(a,b) <= 0 ? a : b);
                }
            }
        }
        var remaining = new ArrayList<Hit>();
        for (Hit hit : rows.subList(end,rows.size())) {
            Anchor close = nearest(prior,hit.pos());
            if (hit.order().compareTo(policy.primary) == 0) {
                held.printRecord(pass.label(),hit.trait(),hit.chr(),hit.pos(),hit.id(),hit.value(),hit.line(),
                        "PRIMARY_BOUNDARY","NA","NA","NA");
                boundary++;
            } else if (close != null && Math.abs(close.marker.pos()-hit.pos()) <= policy.radius) {
                held.printRecord(pass.label(),hit.trait(),hit.chr(),hit.pos(),hit.id(),hit.value(),hit.line(),
                        "PRIOR_REGION",close.index.id(),close.marker.id(),Math.abs(close.marker.pos()-hit.pos()));
                occupied++;
            } else {
                remaining.add(hit);
            }
        }
        pass.clump(remaining,blocks);
    }

    void signal(Pass pass, Block block) throws IOException {
        Hit index = block.lead();
        boolean first = index.order().compareTo(policy.primary) < 0;
        if (first) primary++; else secondary++;
        // Scope is per trait. The reader admits a single row per trait and ID.
        int other = block.members().size()-1;
        if (other > 0) supported++;
        if (pass.panels != null) {
            pass.panels.signal(pass.label(),pass.number,index.id());
            signals.printRecord(pass.label(),pass.number,first ? "PRIMARY" : "SECONDARY",index.trait(),index.chr(),
                    index.pos(),index.id(),index.value(),other,other == 0 ? "UNSUPPORTED" : "SUPPORTED",
                    "NA","NA","SEE_PANEL_COUNTS");
            return;
        }
        byte[] data = pass.bed.readPackedRow(pass.variants.get(index.id()));
        int n = 0, count = 0;
        for (int i : pass.founders) {
            int bits = (data[i >>> 2] >>> (2*(i & 3))) & 3;
            if (bits == 1) continue;
            n++;
            count += bits == 0 ? 2 : bits == 2 ? 1 : 0;
        }
        int mac = Math.min(count,2*n-count);
        if (n == 0) noCalls++;
        else if (mac == 0) fixed++;
        signals.printRecord(pass.label(),pass.number,first ? "PRIMARY" : "SECONDARY",index.trait(),index.chr(),
                index.pos(),index.id(),index.value(),other,other == 0 ? "UNSUPPORTED" : "SUPPORTED",
                n,mac,n == 0 ? "NO_CALLS" : mac == 0 ? "FIXED" : "POLYMORPHIC");
    }

    int finish(Pass pass, Map<String,Object> manifest, List<String> warnings) throws IOException {
        if (primary+secondary != pass.number) throw new IOException("Inconsistent tier signal count");
        manifest.put("tiers_r2_" + pass.label(), Map.of("primary",primary,"secondary",secondary,
                "supported",supported,"unsupported",pass.number-supported,"held_by_prior",occupied,
                "on_primary_boundary",boundary,"fixed_indices",pass.panels == null ? fixed : "NA",
                "uncalled_indices",pass.panels == null ? noCalls : "NA"));
        if (boundary > 0) warnings.add("WARNING. " + boundary + " exact primary threshold rows at r2 "
                + pass.label() + " are outside both strict tiers. Review held.tsv.");
        if (pass.number > supported) warnings.add("WARNING. " + (pass.number-supported)
                + " unsupported indices at r2 " + pass.label() + " have no other assigned marker in the same tier. "
                + "Inspect signals.tsv and panel coverage before interpreting independence.");
        if (fixed+noCalls > 0) warnings.add("WARNING. At r2 " + pass.label() + ", " + fixed
                + " fixed and " + noCalls + " uncalled indices cannot establish LD. Check ancestry and founder IDs.");
        return occupied+boundary;
    }
}
