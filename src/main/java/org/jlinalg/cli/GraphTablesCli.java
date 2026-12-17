/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;

/** Convert a prepared attributed directed network into a plotting-ready tidygraph. */
final class GraphTablesCli {
    private GraphTablesCli() {}
    private static final String HELP = """
            graph-tables convert --nodes NODES.tsv --edges EDGES.tsv --rscript EXE --out NEW
              [--node-numbers FIELD,...] [--edge-numbers FIELD,...] [--timeout 300]
              Use name as the first node column and from, to as the first two edge columns.
              Additional columns are text unless explicitly listed as numeric attributes.
              Directed links, parallel edges, loops and isolates retain their input order.
              SKIP3. Restore files or install R with igraph and tidygraph where permitted.
              FAIL2. Check the headers, identifiers, attribute types and output path.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || List.of(args).contains("--help")) { out.print(HELP); return 0; }
        try {
            if (!args[0].equals("convert")) throw new IllegalArgumentException("Choose convert");
            var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),
                    Set.of("nodes","edges","node-numbers","edge-numbers","rscript","timeout","out"));
            return VariantScoreAnalysis.execute("graph-tables","convert",opts,out,err,(dir,m,w) -> {
                var nodes = new HashSet<String>();
                copy(dir,m,opts,nodes,true);
                copy(dir,m,opts,nodes,false);
                Path script = Files.writeString(dir.resolve("convert.R"),SCRIPT);
                Path log = dir.resolve("backend.log");
                int code = process(List.of(FollowupSupport.required(opts,"rscript"),"--vanilla","convert.R"),
                        log,dir,positive(opts.getOrDefault("timeout","300"),"timeout"));
                if (code==3) throw new VariantScoreAnalysis.Unavailable(
                        "Install igraph and tidygraph with their dependencies in the selected R library. "+diagnostic(log));
                if (code!=0) throw new IOException("Graph conversion failed. "+diagnostic(log));
                if (Files.size(log)>0) w.add("R wrote diagnostics. Inspect backend.log for package or conversion warnings.");
                for (String file : List.of("nodes.tsv","edges.tsv","graph.rds","versions.tsv")) {
                    Path path = dir.resolve(file);
                    if (!Files.isRegularFile(path) || Files.size(path)==0) throw new IOException("Missing R product "+file);
                }
                try (var rows = open(dir.resolve("versions.tsv"),"R","igraph","tidygraph")) {
                    var row = rows.iterator().next();
                    for (String name : List.of("R","igraph","tidygraph")) m.put(name+"_version",field(row,name));
                }
                Files.delete(script);
                for (String prefix : List.of("nodes","edges")) {
                    Files.delete(dir.resolve(prefix+".input"));
                    Files.delete(dir.resolve(prefix+".types"));
                }
            });
        } catch (Exception ex) {
            err.println("FAIL2. "+ex.getMessage()+". See graph-tables --help.");
            return 2;
        }
    }

    private static void copy(Path dir, Map<String,Object> m, Map<String,String> opts, Set<String> nodes,
                             boolean vertices) throws IOException {
        String key = vertices ? "nodes" : "edges";
        String numbers = vertices ? "node-numbers" : "edge-numbers";
        List<String> ids = vertices ? List.of("name") : List.of("from","to");
        Pin source = input(opts,key);
        long count = 0;
        try (var rows = open(source.path(),ids.toArray(String[]::new));
             var writer = Files.newBufferedWriter(dir.resolve(key+".input"))) {
            List<String> columns = rows.getHeaderNames();
            if (!columns.subList(0,ids.size()).equals(ids))
                throw new IOException("Start "+key+" with columns "+ids);
            for (String column : columns) {
                if (!column.matches("[A-Za-z][A-Za-z0-9._]*"))
                    throw new IOException("Use simple column names starting with a letter in "+key);
            }
            Set<String> numeric = new HashSet<>();
            if (opts.containsKey(numbers)) {
                for (String name : opts.get(numbers).split(",",-1))
                    if (!columns.contains(name) || ids.contains(name) || !numeric.add(name))
                        throw new IOException("Check --"+numbers+". Expected a unique non-ID attribute, found "+name);
            }
            Files.write(dir.resolve(key+".types"),columns.stream()
                    .map(c -> numeric.contains(c) ? "numeric" : "character").toList());
            writer.write(String.join("\t",columns)+"\n");
            for (var row : rows) {
                var values = new ArrayList<String>();
                for (String c : columns) {
                    String value = numeric.contains(c) && row.isConsistent() && row.get(c).isEmpty()
                            ? "NA" : field(row,c);
                    if (value.indexOf('"')>=0 || value.chars().anyMatch(Character::isISOControl) || !value.equals(value.strip()))
                        throw new IOException("Check quotes and whitespace in "+key+" row "+row.getRecordNumber());
                    if (numeric.contains(c) && !value.equals("NA")) value = Double.toString(number(value,c));
                    if (ids.contains(c)) {
                        if (vertices && !nodes.add(value)) throw new IOException("Repeated node "+value);
                        if (!vertices && !nodes.contains(value)) throw new IOException("Unknown endpoint "+value);
                    }
                    values.add(value);
                }
                writer.write(String.join("\t",values)+"\n");
                count++;
            }
        }
        source.check();
        if (count==0) throw new IOException("Empty "+key+" table");
        m.put(key+"_sha256",source.sha256());
        m.put(key+"_count",count);
    }

    private static final String SCRIPT = """
            options(warn=1)
            packages <- c("igraph","tidygraph")
            missing <- packages[!vapply(packages,requireNamespace,logical(1),quietly=TRUE)]
            if (length(missing)) {
                cat("Missing R packages",paste(missing,collapse=", "),"\\n")
                quit(status=3)
            }
            load_table <- function(prefix) {
                types <- readLines(paste0(prefix,".types"))
                tab <- read.delim(paste0(prefix,".input"),quote="",comment.char="",na.strings=NULL,
                                  colClasses="character",encoding="UTF-8",check.names=FALSE)
                for (i in which(types=="numeric")) {
                    values <- tab[[i]]
                    values[values=="NA"] <- NA_character_
                    tab[[i]] <- as.numeric(values)
                    stopifnot(identical(is.na(tab[[i]]),is.na(values)))
                }
                tab
            }
            nodes <- load_table("nodes")
            edges <- load_table("edges")
            g <- igraph::graph_from_data_frame(edges,directed=TRUE,vertices=nodes)
            tg <- tidygraph::as_tbl_graph(g)
            saveRDS(tg,"graph.rds")
            saved <- readRDS("graph.rds")
            stopifnot(inherits(saved,"tbl_graph"),igraph::is_directed(saved))
            expected <- edges
            expected$from <- match(edges$from,nodes$name)
            expected$to <- match(edges$to,nodes$name)
            write_checked <- function(active,reference) {
                tab <- as.data.frame(tidygraph::as_tibble(saved,active=active))
                stopifnot(identical(names(tab),names(reference)),nrow(tab)==nrow(reference))
                for (field in names(reference)) {
                    x <- tab[[field]]
                    stopifnot(identical(x,reference[[field]]))
                    if (is.double(x)) tab[[field]] <- sprintf("%.17g",x)
                }
                write.table(tab,paste0(active,".tsv"),row.names=FALSE,quote=FALSE,sep="\\t",fileEncoding="UTF-8")
            }
            write_checked("nodes",nodes)
            write_checked("edges",expected)
            write.table(data.frame(R=as.character(getRversion()),igraph=as.character(packageVersion("igraph")),
                                   tidygraph=as.character(packageVersion("tidygraph"))),
                        "versions.tsv",sep="\\t",quote=FALSE,row.names=FALSE)
            """;
}
