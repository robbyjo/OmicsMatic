/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVRecord;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Iyer et al., R017. The article and the released notebook have different boundary rules. */
final class SelectSimCli {
    private SelectSimCli() {}
    private static final String HELP = """
            selectsim fit --matrix-dir ONCOKB_OUTPUT --samples META --cohort LABEL --rscript EXE --out NEW
              META columns are sample, subtype and tumor. Use arm (P or M) for matched analysis.
              --scope pan|tumor|both|matched (default pan) --panels combined|separate|both (default combined)
              --provider-version 0.0.1.3|0.1.6 (default historical 0.0.1.3) --genes SHARED_GENES
              --permutations 1000 --seed 42 --cores 1 --minimum 31 --timeout 86400
            selectsim replicate --input PAIRS.tsv --out NEW
              Use complete TCGA, MSK Primary and DFCI Primary results. Panel all takes priority.
            selectsim compare --input PAIRS.tsv --out NEW
              Compare P, M, null_P and null_M runs 1 to 10. Check paper and notebook columns.
            SKIP3. Restore files and install the specified SelectSim release in R.
            FAIL2. Correct the reported inputs or computation and use a new --out. See docs/selectsim.md.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || Arrays.asList(args).contains("--help")) { out.print(HELP); return 0; }
        try {
            var allowed = switch (args[0]) {
                case "fit" -> Set.of("out","matrix-dir","samples","cohort","scope","panels","genes","permutations",
                        "seed","cores","minimum","timeout","rscript","provider-version");
                case "replicate","compare" -> Set.of("out","input");
                default -> throw new IllegalArgumentException("Unknown SelectSim operation");
            };
            var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),allowed);
            return VariantScoreAnalysis.execute("selectsim",args[0],opts,out,err,(dir,m,w)->{
                if (args[0].equals("fit")) {
                    SelectSimFit.run(opts,dir,m,w);
                } else {
                    var p=input(opts,"input");
                    m.put("input_sha256",p.sha256());
                    if (args[0].equals("replicate")) replicate(p.path(),dir,m,w);
                    else SelectSimCompare.run(p.path(),dir,m,w);
                    p.check();
                }
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. "+ex.getMessage()+". See selectsim --help.");
            return 2;
        }
    }

    record Pair(String first, String second) implements Comparable<Pair> {
        static Pair read(CSVRecord r) throws IOException {
            String a=field(r,"SFE_1"), b=field(r,"SFE_2");
            if (a.equals(b) || !a.equals(a.strip()) || !b.equals(b.strip()) ||
                    Set.of("NA","NaN").contains(a) || Set.of("NA","NaN").contains(b))
                throw new IOException("Invalid gene pair at row "+r.getRecordNumber());
            return a.compareTo(b)<0 ? new Pair(a,b) : new Pair(b,a);
        }
        public int compareTo(Pair p) {
            int c=first.compareTo(p.first);
            return c==0 ? second.compareTo(p.second) : c;
        }
    }

    static double fdr(CSVRecord r) throws IOException {
        double v=number(field(r,"nFDR2"),"nFDR2");
        if (v<0 || v>1) throw new IOException("Out-of-range nFDR2 at row "+r.getRecordNumber());
        return v;
    }

    private static final List<String> PRIMARY=List.of("TCGA","MSK Primary","DFCI Primary");
    private record Hit(String type,double q) {}
    private record Context(String tumor, Pair pair) {}
    private static final class Evidence {
        private final Map<String,Hit> panels=new TreeMap<>();
        private void add(String panel,Hit hit) throws IOException {
            if (panels.putIfAbsent(panel,hit)!=null)
                throw new IOException("Duplicate cohort, tumor, panel and gene pair. Check repeated or reversed rows.");
        }
        boolean supports(String type,boolean paper) {
            Hit all=panels.get("all");
            if (paper && all!=null) return all.type.equals(type) && all.q<.25;
            if (!paper && all!=null && all.type.equals(type) && all.q>.25) return false;
            return panels.values().stream().anyMatch(h->h.type.equals(type) && (paper?h.q<.25:h.q<=.25));
        }
    }

    private static void replicate(Path file, Path dir, Map<String,Object> m,List<String> w) throws Exception {
        Map<Context,Map<String,Evidence>> pairs=new TreeMap<>(Comparator.comparing(Context::tumor).thenComparing(Context::pair));
        Map<String,Set<String>> available=new HashMap<>();
        long count=0;
        try (var rows=open(file,"Cohort","Panel","Tumor_run","SFE_1","SFE_2","type","nFDR2")) {
            for (var r:rows) {
                String c=field(r,"Cohort"), panel=field(r,"Panel"), tumor=field(r,"Tumor_run");
                if (!PRIMARY.contains(c)) throw new IOException("Use primary cohorts only, one of "+PRIMARY);
                if (!tumor.equals("Pan-can") && r.isMapped("Mapped_Tumor_run")) tumor=field(r,"Mapped_Tumor_run");
                if (tumor.equals("no_mapping")) throw new IOException("Exclude no_mapping or supply a harmonized tumor class");
                String type=field(r,"type");
                if (!type.equals("ME") && !type.equals("CO")) throw new IOException("Expected CO or ME");
                available.computeIfAbsent(tumor,k->new HashSet<>()).add(c);
                pairs.computeIfAbsent(new Context(tumor,Pair.read(r)),k->new HashMap<>())
                        .computeIfAbsent(c,k->new Evidence()).add(panel,new Hit(type,fdr(r)));
                count++;
            }
        }
        if (count==0) throw new IOException("No results");
        int consistent=0, discrepant=0, excluded=0;
        try (var table=output(dir,"replication.tsv","Tumor_run","SFE_1","SFE_2","type","paper_cohorts","n_paper",
                "consistent","inclusive_panel_cohorts","n_inclusive","eligible","different_support")) {
            for (var e:pairs.entrySet()) {
                Context k=e.getKey();
                boolean eligible=k.tumor.equals("Pan-can") || available.get(k.tumor).size()==3;
                if (!eligible) excluded++;
                for (String type:List.of("CO","ME")) {
                    var paper=new ArrayList<String>();
                    var inclusive=new ArrayList<String>();
                    for (var c:PRIMARY) {
                        Evidence ev=e.getValue().get(c);
                        if (ev==null) continue;
                        if (ev.supports(type,true)) paper.add(c);
                        if (ev.supports(type,false)) inclusive.add(c);
                    }
                    if (paper.isEmpty() && inclusive.isEmpty()) continue;
                    boolean keep=eligible && paper.size()>=2;
                    if (keep) consistent++;
                    if (!paper.equals(inclusive)) discrepant++;
                    table.printRecord(k.tumor,k.pair.first,k.pair.second,type,String.join("|",paper),paper.size(),keep,
                            String.join("|",inclusive),inclusive.size(),eligible,!paper.equals(inclusive));
                }
            }
        }
        if (available.values().stream().noneMatch(a->a.size()>=2))
            throw new IOException("Provide at least two primary cohorts for a shared tumor analysis");
        if (excluded>0) w.add(excluded+" tumor/pair groups have incomplete tumor-class coverage. Review eligible before interpretation.");
        if (discrepant>0) w.add(discrepant+" directions differ under inclusive FDR and same-direction panel screening. Inspect different_support.");
        w.add("Use unfiltered pair tables. An absent all-panel row means untestable, never a failed significance test.");
        m.put("input_rows",count);m.put("tested_contexts",pairs.size());m.put("consistent",consistent);
        m.put("threshold","nFDR2 < 0.25 in two or more primary cohorts with the same direction");
    }
}
