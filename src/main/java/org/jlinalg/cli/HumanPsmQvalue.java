/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.*;
import java.util.*;

import static org.jlinalg.cli.FollowupSupport.required;

/** PSM-level target/decoy sensitivity on the observed human interact reports. */
final class HumanPsmQvalue {
    private final String score;
    private final boolean pooled, plusOne;
    private final double cutoff;
    private final Map<String,NavigableMap<Double,HumanPsmCurve.Tier>> curves=new TreeMap<>();
    private int unavailable;

    HumanPsmQvalue(Map<String,String> options,double cutoff) {
        score=required(options,"score");
        if (!Set.of("probability","hyperscore","expect").contains(score))
            throw new IllegalArgumentException("Choose --score probability, hyperscore or expect");
        pooled=switch (required(options,"scope")) {
            case "pooled" -> true;
            case "run" -> false;
            default -> throw new IllegalArgumentException("Choose --scope pooled or run");
        };
        plusOne=switch (required(options,"correction")) {
            case "plus-one" -> true;
            case "none" -> false;
            default -> throw new IllegalArgumentException("Choose --correction plus-one or none");
        };
        this.cutoff=cutoff;
    }

    private String pool(String run) { return pooled ? "pooled" : run; }

    private double score(HumanPsmXml.Psm p) {
        return switch(score) {
            case "probability" -> p.probability();
            case "hyperscore" -> p.hyperscore();
            case "expect" -> p.expect();
            default -> throw new IllegalStateException("Invalid score");
        };
    }

    // Do not retain full XML records in memory or estimate from probability-filtered targets.
    void fit(Map<String,Path> files,Map<String,List<String>> layout,Path dir,List<String> warnings) throws IOException {
        var populations=new TreeMap<String,HumanPsmCurve>();
        for (var names:layout.values()) for (String run:names) {
            var population=populations.computeIfAbsent(pool(run),k->new HumanPsmCurve(!score.equals("expect"),plusOne));
            HumanPsmXml.read(files.get(run),run,p->{
                String label=HumanPsmCounts.classify(p,0,true).name();
                if (label.equals("kept") || label.equals("decoy")) population.add(score(p),label.equals("decoy"));
            });
        }
        try (var out=Files.newBufferedWriter(dir.resolve("curve.tsv"));
             var groups=Files.newBufferedWriter(dir.resolve("pools.tsv"))) {
            out.write("pool\tscore\ttargets\tdecoys\tcumulative_targets\tcumulative_decoys\tfdr\tq\n");
            groups.write("pool\ttargets\tdecoys\ttiers\taccepted_targets\tboundary_score\tstatus\n");
            for (var entry:populations.entrySet()) {
                String name=entry.getKey();
                var levels=entry.getValue().finish();
                curves.put(name,levels);
                long targets=0, decoys=0, kept=0;
                String boundary="NA";
                for (var tier:levels.entrySet()) {
                    var v=tier.getValue();
                    targets=v.cumulativeTargets();
                    decoys=v.cumulativeDecoys();
                    if (v.q()<=cutoff && v.targets()>0) {
                        kept+=v.targets();
                        boundary=tier.getKey().toString();
                    }
                    out.write(name+"\t"+tier.getKey()+"\t"+v.targets()+"\t"+v.decoys()+"\t"+targets+"\t"+decoys
                            +"\t"+numeric(v.fdr())+"\t"+numeric(v.q())+"\n");
                }
                boolean absent=targets==0 || decoys==0;
                if (absent) {
                    unavailable++;
                    warnings.add("UNESTIMABLE. "+name+" has "+targets+" targets and "+decoys+
                            " decoys. No q-values or accepted targets for this pool. Check the unfiltered reports.");
                }
                groups.write(name+"\t"+targets+"\t"+decoys+"\t"+levels.size()+"\t"+kept+"\t"+boundary+"\t"
                        +(absent?"UNESTIMABLE":kept==0?"NO_RESULT":"OK")+"\n");
            }
        }
    }

    int unavailable() {return unavailable;}

    private static String numeric(double n) {return Double.isFinite(n) ? Double.toString(n) : "NA";}

    record Match(String decision,String suffix) {}

    Match decide(String run,HumanPsmXml.Psm p,String label) {
        String name=pool(run);
        double s=score(p),q=Double.NaN;
        if (label.equals("kept") || label.equals("decoy")) {
            var tier=curves.get(name).get(s);
            if (tier==null) throw new IllegalArgumentException("Score missing from first pass. Check inputs");
            q=tier.q();
            if (label.equals("kept")) {
                if (!Double.isFinite(q)) label="unestimable";
                else if (q>cutoff) label="above_q";
            }
        }
        return new Match(label,"\t"+name+"\t"+s+"\t"+numeric(q));
    }
}
