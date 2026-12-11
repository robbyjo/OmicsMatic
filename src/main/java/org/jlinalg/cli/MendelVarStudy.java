/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.Gson;
import com.google.gson.GsonBuilder;
import java.io.BufferedReader;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.LinkedHashMap;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;

/** Read the two published P120 worksheets, retaining separate coordinate builds and evidence sets. */
final class MendelVarStudy {
    static final String HELP = "mendelvar study --workbook P120.xlsx --out NEW [--compare disease_overlap.txt]";
    private static final Gson JSON = new GsonBuilder().setPrettyPrinting().create();
    private static final List<String> METHODS = List.of("pops", "v2g", "coding", "twas_coloc", "mendelian");
    private static final String LEAD_HEADER = "worksheet_row\tsource\tID\tchrom\tposition_grch38\teffect_allele\tother_allele\teaf\tconsequence\tnearest_gene\tbeta\tse\tdirection\tp_value\ti2_percent\theterogeneity_p\tsample_n";
    private static final String EVIDENCE_HEADER = "worksheet_row\tID\tchrom\tposition_grch37\tgene_name\ttranscript_start_grch37\ttranscript_end_grch37\tpops\tv2g\tcoding\ttwas_coloc\tmendelian\tpublished_sum\tcalculated_sum";
    private static final List<String> ST17 = List.of("SNP","Chromosome","Position*","Gene","Transcript Start","Transcript End",
            "PoPS-score in >90th percentile","Varinat-to-Gene priortization","Coding variant","TWAS and colocalization with PP > .75",
            "Mendelian disease gene","Gene prioritization sum");
    private static final String SCOPE = "Table 17 contains genes selected with at least two mapping methods. "
            + "Keep the paper-wide 278 Mendelian genes at 168 of 350 loci separate from Table 17 flagged rows. "
            + "For all mapping methods the text reports 259 genes at 205 loci. Compare these to the observed workbook counts. "
            + "GCST90572791 excludes 23andMe. Use rsIDs to join Table 7 GRCh38 to Table 17 GRCh37.";
    private record Pair(String id, String gene) {}
    private record Evidence(int row, List<String> values, List<String> flags, int score, int sum) {
        Pair pair() { return new Pair(values.get(0), values.get(3)); }
        boolean flagged() { return flags.get(4).equals("1"); }
    }
    private record Lead(int row, List<String> values) {}
    private final Map<String,Lead> leads = new LinkedHashMap<>();
    private final List<Evidence> evidence = new ArrayList<>();
    private final List<String> warnings = new ArrayList<>();
    private final Set<String> builds = new LinkedHashSet<>();
    private final Set<String> headers = new LinkedHashSet<>();

    private MendelVarStudy() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (Arrays.asList(args).contains("--help")) { out.println(HELP); return 0; }
        try {
            var options = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),Set.of("workbook","out","out-dir","compare"));
            if (options.containsKey("out-dir")) {
                if (options.containsKey("out")) throw new IOException("Choose one output directory");
                options.put("out",options.remove("out-dir"));
            }
            Path workbook = Path.of(FollowupSupport.required(options,"workbook"));
            Path target = Path.of(FollowupSupport.required(options,"out"));
            int[] status = {0};
            FollowupSupport.transaction(options,"mendelvar-study",(stage,manifest) -> {
                var study = new MendelVarStudy();
                try {
                    if (!Files.isRegularFile(workbook)) throw new NoSuchFileException(workbook.toString());
                    try (var data = new DeepRipeWorkbook(workbook)) {
                        data.rows("ST7",study::lead);
                        data.rows("ST17",study::annotation);
                    }
                    if (study.leads.isEmpty() || study.evidence.isEmpty() || study.headers.size()!=2 || study.builds.size()!=2)
                        throw new IOException("Missing original data, header or genome-build note in ST7/ST17");
                    var comparison = options.containsKey("compare") ? readPairs(Path.of(options.get("compare"))) : null;
                    var summary = study.write(stage,comparison);
                    summary.put("input_workbook_sha256",FollowupSupport.hash(workbook));
                    if (comparison!=null) summary.put("comparison_sha256",FollowupSupport.hash(Path.of(options.get("compare"))));
                    Files.writeString(stage.resolve("summary.json"),JSON.toJson(summary)+"\n");
                    manifest.put("workbook_sha256",summary.get("input_workbook_sha256"));
                    study.warnings.add(SCOPE);
                } catch (NoSuchFileException absent) {
                    status[0]=3;
                    study.warnings.add("SKIP3. Missing input "+absent.getMessage()+". Restore the named workbook or comparison TSV and rerun in a new directory.");
                } catch (IllegalArgumentException | IOException invalid) {
                    status[0]=2;
                    study.warnings.add("FAIL2. "+invalid.getMessage()+". Check the study worksheet, source flags, build footnotes and comparison header. Retry in a new directory.");
                }
                if (status[0]!=0) {
                    for (String name:List.of("lead_variants.tsv","prioritization.tsv","mendelian_pairs.tsv","locus_rollup.tsv","comparison.tsv","summary.json"))
                        Files.deleteIfExists(stage.resolve(name));
                }
                manifest.put("warnings",study.warnings);
                Files.writeString(stage.resolve("WARNINGS.md"),String.join("\n\n",study.warnings)+"\n");
                String state=switch(status[0]) {case 3 -> "skipped"; case 2 -> "failed"; default -> "completed-with-warnings";};
                Files.writeString(stage.resolve("analysis-status.json"),JSON.toJson(Map.of("status",state,"exit_code",status[0]))+"\n");
            });
            err.print(Files.readString(target.resolve("WARNINGS.md")));
            if (status[0]==0) out.println("Wrote published P120 study results to "+target);
            return status[0];
        } catch (Exception invalid) {
            err.println("FAIL2. "+invalid.getMessage()+". "+HELP);
            return 2;
        }
    }

    private static String cell(List<String> row,int i) { return i<row.size() ? row.get(i) : ""; }
    private static String normalized(String value) { return value.replaceAll("\\s+"," ").trim(); }
    private static void require(boolean good,String message) throws IOException { if (!good) throw new IOException(message); }
    private static int positive(String value,String where) throws IOException {
        try { int n=Integer.parseInt(value); if(n>0) return n; } catch (NumberFormatException ignored) { }
        throw new IOException("Expected positive integer at "+where+", saw "+value);
    }
    private boolean preamble(String sheet,int number,List<String> row,String build) {
        if (number==1 || row.stream().allMatch(String::isBlank)) return true;
        if (cell(row,0).contains("genome build "+build) && cell(row,1).isBlank()) {
            builds.add(sheet); return true;
        }
        return false;
    }
    private void lead(int row,List<String> cells) throws IOException {
        if (preamble("ST7",row,cells,"GRCh38")) return;
        if (row==2) {
            var expected=List.of("Source","Lead variant","Chromosome","Position*","Effect allele","Non-effect allele","EAF","Consequence","Nearest gene");
            for (int i=0;i<expected.size();i++) require(normalized(cell(cells,i)).equals(expected.get(i)),"Unexpected ST7 column "+(i+1));
            headers.add("ST7");return;
        }
        if ((row==3 || row==4) && cell(cells,0).isBlank() && cell(cells,1).isBlank()) return;
        String source=cell(cells,0), id=cell(cells,1);
        require((source.equals("Hypo") || source.equals("TSH")) && !id.isBlank() && !cell(cells,2).isBlank(),"Invalid ST7 lead at row "+row);
        positive(cell(cells,3),"ST7 D"+row);
        var values=new ArrayList<String>();
        for(int i=0;i<16;i++) values.add(cell(cells,i));
        require(leads.putIfAbsent(id,new Lead(row,values))==null,"Duplicate ST7 lead ID "+id);
    }
    private void annotation(int row,List<String> cells) throws IOException {
        if (preamble("ST17",row,cells,"GRCh37")) return;
        if (row==2) {
            for(int i=0;i<ST17.size();i++) require(normalized(cell(cells,i)).equals(ST17.get(i)),"Unexpected ST17 column "+(i+1));
            headers.add("ST17");return;
        }
        require(!cell(cells,0).isBlank() && !cell(cells,1).isBlank() && !cell(cells,3).isBlank(),"Invalid ST17 variant/gene at row "+row);
        positive(cell(cells,2),"ST17 C"+row);
        positive(cell(cells,4),"ST17 E"+row);positive(cell(cells,5),"ST17 F"+row);
        var flags=new ArrayList<String>(); int sum=0;
        for(int col=6;col<=10;col++) {
            String marker=cell(cells,col).strip();
            require(marker.isEmpty() || marker.equals("×"),"Unrecognized evidence mark '"+marker+"' at ST17 row "+row+", column "+(col+1));
            flags.add(marker.isEmpty() ? "0" : "1");
            if(!marker.isEmpty()) sum++;
        }
        int score=positive(cell(cells,11),"ST17 L"+row);
        if(score!=sum || score<2 || score>5) warnings.add("ST17 row "+row+" retains reported sum "+score+" and calculated five-flag sum "+sum+".");
        evidence.add(new Evidence(row,List.copyOf(cells.subList(0,6)),flags,score,sum));
    }

    private static void table(Path dir,String name,String header,List<List<String>> rows) throws IOException {
        try(var out=Files.newBufferedWriter(dir.resolve(name))) {
            out.write(header);out.newLine();
            for(var row:rows) {
                for(String item:row) require(!item.contains("\t") && !item.contains("\n") && !item.contains("\r"),"Multiline value in "+name);
                out.write(String.join("\t",row));out.newLine();
            }
        }
    }
    private static Map<Pair,Integer> readPairs(Path path) throws IOException {
        if(!Files.isRegularFile(path)) throw new NoSuchFileException(path.toString());
        Map<Pair,Integer> pairs=new LinkedHashMap<>();
        try(BufferedReader input=FollowupSupport.textReader(path)) {
            String line=input.readLine();
            require(line!=null,"Empty comparison table");
            List<String> header=List.of(line.split("\t",-1));
            int id=header.indexOf("ID"), gene=header.indexOf("gene_name");
            require(id>=0 && gene>=0 && header.lastIndexOf("ID")==id && header.lastIndexOf("gene_name")==gene,"Comparison needs unique ID and gene_name columns");
            int row=1;
            while ((line=input.readLine())!=null) {
                row++; if(line.isBlank()) continue;
                var fields=line.split("\t",-1);
                require(fields.length==header.size() && !fields[id].isBlank() && !fields[gene].isBlank(),"Invalid comparison row "+row);
                pairs.merge(new Pair(fields[id],fields[gene]),1,Integer::sum);
            }
        }
        return pairs;
    }

    private Map<String,Object> write(Path stage,Map<Pair,Integer> comparison) throws IOException {
        var leadRows=new ArrayList<List<String>>();
        for(var lead:leads.values()) {
            var row=new ArrayList<>(List.of(Integer.toString(lead.row())));row.addAll(lead.values());leadRows.add(row);
        }
        var rows=new ArrayList<List<String>>();var flaggedRows=new ArrayList<List<String>>();
        Map<String,Set<String>> genesById=new LinkedHashMap<>(),flaggedById=new LinkedHashMap<>();
        Set<String> allGenes=new LinkedHashSet<>(),flaggedGenes=new LinkedHashSet<>();
        Set<Pair> allPairs=new LinkedHashSet<>(),flaggedPairs=new LinkedHashSet<>();
        Map<String,Integer> methods=new LinkedHashMap<>();METHODS.forEach(m->methods.put(m,0));
        int scoreMismatches=0;
        for(var e:evidence) {
            var pair=e.pair();
            var row=new ArrayList<>(List.of(Integer.toString(e.row())));row.addAll(e.values());row.addAll(e.flags());
            row.add(Integer.toString(e.score()));row.add(Integer.toString(e.sum()));rows.add(row);
            if(e.score()!=e.sum())scoreMismatches++;
            allPairs.add(pair);allGenes.add(pair.gene());
            genesById.computeIfAbsent(pair.id(),key->new LinkedHashSet<>()).add(pair.gene());
            for(int i=0;i<METHODS.size();i++) if(e.flags().get(i).equals("1"))methods.merge(METHODS.get(i),1,Integer::sum);
            if(e.flagged()) {
                flaggedRows.add(row);flaggedPairs.add(pair);flaggedGenes.add(pair.gene());
                flaggedById.computeIfAbsent(pair.id(),key->new LinkedHashSet<>()).add(pair.gene());
            }
            if(!leads.containsKey(pair.id())) warnings.add("ST17 row "+e.row()+" has no ST7 entry for "+pair.id()+". Its evidence is retained.");
            else if(!leads.get(pair.id()).values().get(2).equals(e.values().get(1)))
                warnings.add("Chromosome disagreement between ST7 and ST17 for "+pair.id()+". Both source values are retained.");
        }
        List<List<String>> rollup=new ArrayList<>();Set<String> ids=new LinkedHashSet<>(leads.keySet());ids.addAll(genesById.keySet());
        for(String id:ids) {
            var lead=leads.get(id);var genes=genesById.getOrDefault(id,Set.of());var flag=flaggedById.getOrDefault(id,Set.of());
            rollup.add(List.of(id,lead==null ? "" : lead.values().get(0),Integer.toString(genes.size()),Integer.toString(flag.size()),String.join("|",genes),String.join("|",flag)));
        }
        var summary=new LinkedHashMap<String,Object>();
        summary.put("table7_leads",leads.size());summary.put("table7_hypo",leads.values().stream().filter(x->x.values().get(0).equals("Hypo")).count());
        summary.put("table7_tsh",leads.values().stream().filter(x->x.values().get(0).equals("TSH")).count());
        summary.put("table17_rows",rows.size());summary.put("table17_loci",genesById.size());summary.put("table17_genes",allGenes.size());
        summary.put("mendelian_flagged_rows",flaggedRows.size());summary.put("mendelian_flagged_genes",flaggedGenes.size());summary.put("mendelian_flagged_loci",flaggedById.size());
        summary.put("method_flag_counts",methods);summary.put("published_sum_disagreements",scoreMismatches);
        summary.put("article_before_multimethod_selection",Map.of("mendelian_loci",168,"lead_loci",350,"mendelian_genes",278));
        summary.put("article_across_methods",Map.of("genes",259,"loci",205));
        if(comparison!=null) {
            var comparisons=new ArrayList<List<String>>();var union=new LinkedHashSet<>(flaggedPairs);union.addAll(comparison.keySet());int both=0;
            for(var pair:union) {
                boolean marked=flaggedPairs.contains(pair),present=comparison.containsKey(pair);
                if(marked && present)both++;
                comparisons.add(List.of(pair.id(),pair.gene(),marked ? "1":"0",allPairs.contains(pair) ? "1":"0",
                        Integer.toString(comparison.getOrDefault(pair,0)), marked ? (present ? "both" : "published_only") : "comparison_only"));
            }
            table(stage,"comparison.tsv","ID\tgene_name\tpublished_mendelian_flag\tpresent_in_table17\tcomparison_rows\tcategory",comparisons);
            summary.put("comparison",Map.of("published_flagged_pairs",flaggedPairs.size(),"comparison_pairs",comparison.size(),
                    "both",both,"published_only",flaggedPairs.size()-both,"comparison_only",comparison.size()-both));
        }
        table(stage,"lead_variants.tsv",LEAD_HEADER,leadRows);
        table(stage,"prioritization.tsv",EVIDENCE_HEADER,rows);
        table(stage,"mendelian_pairs.tsv",EVIDENCE_HEADER,flaggedRows);
        table(stage,"locus_rollup.tsv","ID\tsource\tselected_genes\tmendelian_genes\tselected_gene_names\tmendelian_gene_names",rollup);
        return summary;
    }
}
