/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.Path;
import java.util.*;
import static org.jlinalg.cli.VariantScoreBenchmarks.*;
import static org.jlinalg.cli.VariantScoreAnalysis.*;
import static org.jlinalg.cli.FollowupSupport.*;

final class BayesDelBenchmark {
    private BayesDelBenchmark() {}
    static final String HELP = """
            bayesdel benchmark --input TSV --score COLUMN --label BINARY_COLUMN --out NEW
                [--unit COLUMN --group COLUMN --max-positives N --direction higher|lower]
            bayesdel severity-odds --input TSV --out NEW  (columns: phenotype, model, a, b, c, d)
            bayesdel evidence --input TSV --score COLUMN --model noAF|addAF --out NEW
                [--scheme pejaver|p174-display --id COLUMN]
            """;
    static int run(String op,String[] args,PrintStream out,PrintStream err) {
        try {
            Set<String> allowed=switch(op) {
                case "benchmark" -> Set.of("input","score","label","unit","group","max-positives","direction","out");
                case "severity-odds" -> Set.of("input","out");
                case "evidence" -> Set.of("input","score","model","scheme","id","out");
                default -> throw new IllegalArgumentException("Unknown analysis "+op);
            };
            var o=options(args,allowed);
            return execute("BayesDel",op,o,out,err,(work,manifest,warnings)->{
                Path input=Path.of(required(o,"input"));
                switch(op) {
                    case "benchmark" -> benchmark(input,work,o,warnings,false);
                    case "severity-odds" -> odds(input,work,warnings);
                    case "evidence" -> evidence(input,work,o,warnings);
                    default -> throw new IllegalArgumentException("Unknown operation");
                }
            });
        } catch(IllegalArgumentException e) { err.println("FAIL2. "+e.getMessage()+". See bayesdel --help."); return 2; }
    }

    static String bin(double score) {
        if(score<=-0.36) return "BP4_moderate";
        if(score<=-0.18) return "BP4_supporting";
        if(score>=0.50) return "PP3_strong";
        if(score>=0.27) return "PP3_moderate";
        if(score>=0.13) return "PP3_supporting";
        return "indeterminate";
    }
    private static void evidence(Path input,Path work,Map<String,String> o,List<String> warnings) throws IOException {
        String name=required(o,"score"),model=required(o,"model"),scheme=o.getOrDefault("scheme","pejaver"),id=o.get("id");
        boolean display=scheme.equals("p174-display");
        if(!(display?model.equals("addAF"):scheme.equals("pejaver")&&model.equals("noAF")))
            throw new IOException("Use --scheme pejaver with --model noAF, or --scheme p174-display with --model addAF to audit the published table");
        if(display) warnings.add("P174 printed addAF values beside color categories from a noAF calibration. These display categories describe the paper only.");
        Set<String> fields=new LinkedHashSet<>(); fields.add(name); if(id!=null) fields.add(id);
        int missing=0,rows=0;
        try(var in=IntogenTables.open(input,fields);var tab=output(work,"evidence.tsv","row","id","model","score","scheme","category")) {
            for(var row:in) {
                check(row); rows++;
                double value=score(row.get(name));
                String category;
                if(Double.isNaN(value)) { category="missing_score"; missing++; }
                else if(display) category=value>=0.13?"pathogenic_direction":value<=-0.18?"benign_direction":"indeterminate";
                else category=bin(value);
                tab.printRecord(row.getRecordNumber(),id==null?"":row.get(id),model,Double.isNaN(value)?"":value,scheme,category);
            }
        }
        if(rows==0) throw new IOException("No score observations");
        if(missing>0) warnings.add(missing+" rows have no score and carry no computational evidence.");
    }
}
