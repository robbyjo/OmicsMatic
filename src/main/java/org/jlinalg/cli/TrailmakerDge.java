/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.apache.commons.csv.*;

import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.TrailmakerRanks.*;

/** Combine cell-by-gene DGE exports in explicit sublibrary order. No raw alignment service. */
final class TrailmakerDge {
    private TrailmakerDge() {}

    private record Part(String label, Pin matrix, List<Cell> cells) {}
    private record Features(List<String> id, List<String> name, List<String> genome) {}

    private static Features features(Pin file) throws IOException {
        List<String> ids=new ArrayList<>(),names=new ArrayList<>(),builds=new ArrayList<>();
        Set<String> seen=new HashSet<>();
        try (var rows=csv(file.path())) {
            for (var r:rows) {
                String id=text(r,"gene_id");
                if (!seen.add(id)) throw new IOException("Repeated gene_id in "+file.path());
                ids.add(id);
                names.add(text(r,"gene_name"));
                builds.add(text(r,"genome"));
            }
        }
        file.check();
        if (ids.isEmpty()) throw new IOException("No features in gene table");
        return new Features(ids,names,builds);
    }

    private static Pin resolve(Path dir,CSVRecord r,String key) throws IOException {
        return Pin.read(dir.resolve(field(r,key)).normalize());
    }

    /** Validate counts before any study subset. A stored zero is not a detected gene. */
    private static long inspect(Part part,int columns,TrailmakerStudy study) throws IOException {
        int n=part.cells.size();
        long[] totals=new long[n];
        int[] genes=new int[n];
        int row=-1,previous=-1;
        long selected=0;
        try (var src=new SplitPipeMatrix.Source(part.matrix.path())) {
            var shape=src.header(n,columns);
            while (src.next(shape)) {
                int i=src.cell(),j=src.gene();
                if (i<row || (i==row && j<=previous))
                    throw new IOException("Use unique coordinates sorted by cell then gene in "+part.label);
                row=i;
                previous=j;
                Cell c=part.cells.get(i);
                if (c.keep()) selected++;
                if (src.count()==0) continue;
                totals[i]=Math.addExact(totals[i],src.count());
                genes[i]++;
                if (study!=null) study.detect(c,j);
            }
        }
        part.matrix.check();
        for (int i=0;i<n;i++) {
            var c=part.cells.get(i);
            if (totals[i]!=c.transcripts() || genes[i]!=c.genes())
                throw new IOException("Metadata gene_count or tscp_count disagrees with matrix in "
                        +part.label+" row "+(i+1)+". Check file pairing and order");
        }
        return selected;
    }

    private static void export(Path folder,List<Part> parts,int width,int count,long entries,
                               TrailmakerStudy study,Map<String,Object> meta,List<String> warnings) throws IOException {
        var cells=new ArrayList<Cell>();
        long[][] qc=study==null ? null : new long[count][3];
        int row=0;
        long emitted=0;
        try (var writer=Files.newBufferedWriter(folder.resolve("count_matrix.mtx"))) {
            writer.write("%%MatrixMarket matrix coordinate integer general\n%Rows=cells, Cols=genes\n");
            writer.write(count+" "+width+" "+entries+"\n");
            for (var part:parts) {
                int[] newRow=new int[part.cells.size()];
                for (int i=0;i<newRow.length;i++) {
                    var c=part.cells.get(i);
                    if (c.keep()) {
                        newRow[i]=++row;
                        if (study!=null) cells.add(c);
                    }
                }
                try (var src=new SplitPipeMatrix.Source(part.matrix.path())) {
                    var shape=src.header(newRow.length,width);
                    while (src.next(shape)) {
                        int x=newRow[src.cell()];
                        if (x==0) continue;
                        writer.write(x+" "+(src.gene()+1)+" "+src.count()+"\n");
                        emitted++;
                        if (study!=null) study.add(qc[x-1],src.gene(),src.count());
                    }
                }
                part.matrix.check();
                if (!FollowupSupport.hash(part.matrix.path()).equals(part.matrix.sha256()))
                    throw new IOException("Matrix changed during combination");
            }
        }
        if (emitted!=entries || row!=count) throw new IOException("Combined dimensions changed");
        if (study!=null) study.write(folder.getParent().getParent(),meta,warnings,cells,qc);
    }

    static void combine(TrailmakerRanks ranks,Map<String,String> opts,Path dir,Map<String,Object> meta,
                        List<String> warnings) throws IOException {
        Pin libraries=input(opts,"libraries");
        String p158=opts.getOrDefault("p158","false");
        if (!Set.of("true","false").contains(p158) || p158.equals("true") && !opts.get("stage").equals("filtered"))
            throw new IOException("Use --p158 true only with --stage filtered");
        Path parent=libraries.path().getParent();
        Path folder=Files.createDirectories(dir.resolve("all-sample").resolve("DGE_"+ranks.resultStage()));
        meta.put("libraries_sha256",libraries.sha256());
        var sources=new LinkedHashMap<String,Object>();
        var parts=new ArrayList<Part>();
        Features reference=null;
        List<String> columns=null;
        TrailmakerStudy study=null;
        long entries=0;
        try (var table=open(libraries.path(),"sublibrary","matrix","genes","cells");
             var target=CSVFormat.DEFAULT.print(Files.newBufferedWriter(folder.resolve("cell_metadata.csv")))) {
            for (var r:table) {
                String label=field(r,"sublibrary");
                if (sources.containsKey(label) || sources.containsKey("combined") ||
                        !(label.matches("s[1-9][0-9]*") || parts.isEmpty() && label.equals("combined")))
                    throw new IOException("Specify distinct s1, s2, ... labels or one combined export");
                Pin matrix=resolve(parent,r,"matrix"), genes=resolve(parent,r,"genes"), cells=resolve(parent,r,"cells");
                for (var part:parts) if (Files.isSameFile(matrix.path(),part.matrix.path()))
                    throw new IOException("Same matrix repeated in multiple sublibraries");
                sources.put(label,Map.of("matrix",matrix.sha256(),"genes",genes.sha256(),"cells",cells.sha256()));
                Features current=features(genes);
                if (reference==null) {
                    reference=current;
                    try (var source=csv(genes.path());
                         var dest=CSVFormat.DEFAULT.print(Files.newBufferedWriter(folder.resolve("all_genes.csv")))) {
                        dest.printRecord(source.getHeaderNames());
                        for (var row:source) dest.printRecord(row);
                    }
                    genes.check();
                    int repeated=current.name.size()-new HashSet<>(current.name).size();
                    if (repeated>0) warnings.add(repeated+" additional occurrences of gene symbols. "
                            +"Distinct gene IDs are preserved. Review names before joining on symbols.");
                    if (p158.equals("true")) study=new TrailmakerStudy(current.id,current.name);
                } else if (!reference.equals(current))
                    throw new IOException("Gene order, IDs, symbols or genomes differ in "+label);
                var group=new ArrayList<Cell>();
                try (var source=csv(cells.path())) {
                    if (columns==null) {
                        columns=source.getHeaderNames();
                        target.printRecord(columns);
                    } else if (!columns.equals(source.getHeaderNames()))
                        throw new IOException("Use the same metadata header order for every sublibrary");
                    int idx=columns.indexOf("bc_wells");
                    for (var row:source) {
                        Cell cell=ranks.add(row,label);
                        group.add(cell);
                        if (cell.keep()) {
                            var values=row.toList();
                            values.set(idx,cell.id());
                            target.printRecord(values);
                        }
                    }
                }
                cells.check();
                var part=new Part(label,matrix,group);
                entries=Math.addExact(entries,inspect(part,current.id.size(),study));
                parts.add(part);
            }
        }
        libraries.check();
        if (reference==null) throw new IOException("Empty sublibrary manifest");
        meta.put("input_sha256",sources);
        meta.put("genes",reference.id.size());
        meta.put("stored_entries",entries);
        if (ranks.retained==0) {
            FollowupSupport.removeTree(folder.getParent());
            return;
        }
        export(folder,parts,reference.id.size(),Math.toIntExact(ranks.retained),entries,study,meta,warnings);
        warnings.add("DGE rows follow input order. Keep sublibrary suffixes. The supplied cell universe and "
                +"read totals cannot recover upstream exclusions. Use all-sample/DGE_"+ranks.resultStage()
                +" as the combined count export.");
    }
}
