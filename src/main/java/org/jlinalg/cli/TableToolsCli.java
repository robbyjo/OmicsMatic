/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.Path;
import java.util.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;

final class TableToolsCli {
    private TableToolsCli() {}
    private static final String HELP="""
            table-tools MODE --input FILE --out NEW [options]
              Native modes read quoted TSV with unique headers. Only literal NA is missing.
              rename --columns OLD1,OLD2 --to NEW1,NEW2
              join --second FILE --by A,B [--right-by C,D] [--type left|right|inner|full|semi|anti]
                   [--na-matches na|never] [--relationship warn|one-to-one|one-to-many|many-to-one|many-to-many]
              bind --second FILE [--order append|alternate] [--fill true|false]
                   [--id-col NAME] [--labels first,second]
              longer --columns A,B [--names-to name] [--values-to value]
                     [--vary fastest|slowest] [--drop-na false|true]
              wider [--names-from name] [--values-from value] [--id-cols A,B]
                    [--aggregate error|sum|mean|count] [--fill NA]
              stats --columns A,B [--axis rows|columns] [--na-rm false|true] [--id COLUMN]
              import --reader readxl|readr|data.table [--rscript Rscript] [--timeout 300]
                     [--sheet NAME] [--skip 0] [--delimiter tab|comma]  Excel or text.
            Writes table.tsv and a manifest. Read WARNINGS.md. SKIP3 means restore a missing
            input or install the named dependency. FAIL2 means correct the input or options.
            Retry in a new directory. See docs/literature/table-tools.md.
            """;

    static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length==0 || args[0].equals("help") || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            String mode=args[0];
            Set<String> keys=switch (mode) {
                case "rename" -> Set.of("columns","to");
                case "join" -> Set.of("second","by","right-by","type","na-matches","relationship");
                case "bind" -> Set.of("second","order","fill","id-col","labels");
                case "longer" -> Set.of("columns","names-to","values-to","vary","drop-na");
                case "wider" -> Set.of("names-from","values-from","id-cols","aggregate","fill");
                case "stats" -> Set.of("columns","axis","na-rm","id");
                case "import" -> Set.of("reader","rscript","timeout","sheet","skip","delimiter");
                default -> throw new IllegalArgumentException("Choose rename, join, bind, longer, wider, stats or import");
            };
            var options=new HashSet<>(keys);
            options.addAll(List.of("out","input"));
            var opts=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),options);
            return VariantScoreAnalysis.execute("table-tools",mode,opts,out,err,(dir,meta,warnings)->{
                Pin file=input(opts,"input");
                meta.put("input_sha256",file.sha256());
                if (mode.equals("import")) {
                    TableReader.run(file.path(),dir,opts,meta,warnings);
                } else {
                    var data=TableFrame.read(file.path());
                    meta.put("input_rows",data.rows().size());
                    if (keys.contains("second")) {
                        Pin second=input(opts,"second");
                        var other=TableFrame.read(second.path());
                        meta.put("second_sha256",second.sha256());
                        meta.put("second_rows",other.rows().size());
                        if (mode.equals("join")) TableJoin.run(data,other,dir,opts,meta,warnings);
                        else bind(data,other,dir,opts,meta,warnings);
                        second.check();
                    } else if (mode.equals("stats")) TableStatistics.run(data,dir,opts,meta,warnings);
                    else if (mode.equals("rename")) {
                        var before=TableFrame.columns(opts.get("columns"));
                        var after=TableFrame.columns(opts.get("to"));
                        if (before.size()!=after.size()) throw new IOException("Supply one new name for each original name");
                        var names=new ArrayList<>(data.names());
                        for (int i=0;i<before.size();i++) names.set(data.index(before.get(i)),after.get(i));
                        meta.put("original_names",before);
                        meta.put("replacements",after);
                        TableFrame.write(dir,names,data.rows());
                    } else TablePivot.run(mode,data,dir,opts,meta,warnings);
                }
                file.check();
            });
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. "+e.getMessage()+". See table-tools --help.");
            return 2;
        }
    }

    private static void bind(TableFrame a,TableFrame b,Path dir,Map<String,String> opts,
                             Map<String,Object> meta,List<String> warnings) throws IOException {
        String order=opts.getOrDefault("order","append");
        if (!Set.of("append","alternate").contains(order)) throw new IOException("Choose append or alternate");
        boolean alternate=order.equals("alternate");
        int n=a.rows().size(),m=b.rows().size();
        if (alternate && n!=m) throw new IOException("Alternate requires equal row counts. Align the two tables first");
        boolean fill=FollowupSupport.bool(opts,"fill",false);
        String id=opts.get("id-col");
        if (id==null && opts.containsKey("labels")) throw new IOException("Supply --id-col with --labels");
        var labels=TableFrame.columns(opts.getOrDefault("labels","1,2"));
        if (labels.size()!=2 || labels.contains("NA")) throw new IOException("Supply two distinct source labels other than NA");
        var keys=new LinkedHashSet<>(a.names());
        keys.addAll(b.names());
        if (keys.size()!=a.names().size() || keys.size()!=b.names().size()) {
            if (!fill) throw new IOException("Different column sets. Review the headers or enable --fill true for a union");
            warnings.add("Missing columns were filled with NA. Check source labels before merging downstream.");
        }
        var names=new ArrayList<>(keys);
        if (id!=null) names.add(0,id);
        var tables=List.of(a,b);
        int[][] maps=new int[2][];
        for (int i=0;i<2;i++) maps[i]=keys.stream().mapToInt(tables.get(i).names()::indexOf).toArray();
        int total=Math.addExact(n,m);
        List<List<String>> rows=new AbstractList<>() {
            public int size() { return total; }
            public List<String> get(int pos) {
                Objects.checkIndex(pos,total);
                int side=alternate?pos%2:(pos<n?0:1);
                int which=alternate?pos/2:pos-side*n;
                var values=tables.get(side).rows().get(which);
                var row=new ArrayList<String>(names.size());
                if (id!=null) row.add(labels.get(side));
                for (int j:maps[side]) row.add(j<0?"NA":values.get(j));
                return row;
            }
        };
        if (alternate) warnings.add("Rows alternate by position. Confirm that both inputs are in the same order.");
        meta.put("order",order);
        meta.put("fill",fill);
        meta.put("output_rows",total);
        if (id!=null) {
            meta.put("labels",labels);
            meta.put("id_column",id);
        }
        TableFrame.write(dir,names,rows);
    }
}
