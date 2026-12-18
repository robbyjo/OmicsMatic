/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

/** Parse count tables in physical row order. Matching is by exact identifiers, never by symbol. */
final class SplitPipeDge {
    private SplitPipeDge() {}

    private record Table(List<String> header,List<List<String>> rows) {
        int oneOf(String... names) {
            int found=-1;
            for (String name:names) {
                int index=header.indexOf(name);
                if (index<0) continue;
                if (found>=0) throw new IllegalArgumentException("Ambiguous columns "+Arrays.toString(names));
                found=index;
            }
            return found;
        }

        int require(String... names) {
            int col=oneOf(names);
            if (col<0) throw new IllegalArgumentException("Supply column "+String.join(" or ",names));
            return col;
        }
    }

    // Single physical records only. Decoded fields must survive conversion to headerless TSV.
    private static List<String> parse(String line) throws IOException {
        if (line.indexOf('\t')>=0 || line.indexOf('\0')>=0) throw new IOException("Unsafe CSV field");
        List<String> fields=new ArrayList<>();
        StringBuilder field=new StringBuilder();
        boolean quoted=false,closed=false;
        for (int i=0;i<line.length();i++) {
            char ch=line.charAt(i);
            if (quoted) {
                if (ch!='"') field.append(ch);
                else if (i+1<line.length() && line.charAt(i+1)=='"') { field.append(ch); i++; }
                else { quoted=false; closed=true; }
            } else if (ch==',') {
                fields.add(field.toString());
                field.setLength(0);
                closed=false;
            } else if (closed) throw new IOException("Unexpected character after CSV quote");
            else if (ch!='"') field.append(ch);
            else if (field.length()==0) quoted=true;
            else throw new IOException("Unexpected CSV quote");
        }
        if (quoted) throw new IOException("Unclosed quote or multiline CSV field");
        fields.add(field.toString());
        return fields;
    }

    private static Table read(Path path) throws IOException {
        try (var reader=FollowupSupport.textReader(path)) {
            String line=reader.readLine();
            if (line==null) throw new IOException("Missing CSV header");
            var header=parse(line.startsWith("\uFEFF")?line.substring(1):line);
            if (new HashSet<>(header).size()!=header.size()
                    || header.stream().skip(1).anyMatch(String::isBlank))
                throw new IOException("Duplicate or missing CSV column");
            List<List<String>> rows=new ArrayList<>();
            while ((line=reader.readLine())!=null) {
                var row=parse(line);
                if (row.size()!=header.size()) throw new IOException("Wrong CSV field count at line "+(rows.size()+2));
                rows.add(row);
            }
            if (rows.isEmpty()) throw new IOException("Empty CSV body");
            return new Table(header,rows);
        }
    }

    private static String label(List<String> row,int col) throws IOException {
        if (col<0) return "";
        String value=row.get(col);
        if (value.isBlank() || !value.equals(value.strip())) throw new IOException("Blank or padded identifier");
        return value;
    }

    private static boolean different(List<String> row,int col,long observed) throws IOException {
        if (col<0) return false;
        String count=row.get(col);
        if (count.isEmpty() || !count.chars().allMatch(c -> c>='0' && c<='9'))
            throw new IOException("Invalid cell metadata count");
        return Long.parseLong(count)!=observed;
    }

    private static String median(List<Long> values) {
        Collections.sort(values);
        int n=values.size();
        long a=values.get((n-1)/2), b=values.get(n/2);
        return Long.toString(a+(b-a)/2)+((b-a)%2==0?"":".5");
    }

    private static final class Sample {
        final List<Long> depth=new ArrayList<>(), detected=new ArrayList<>();
        long total, probable;
        void add(long n,int genes) {
            total=Math.addExact(total,n);
            depth.add(n);
            detected.add((long)genes);
            if (n>=1000) probable++;
        }
    }

    static Map<String,Long> run(Map<String,Path> files,Path dir,String select,List<String> warnings)
            throws IOException {
        var genes=read(files.get("genes"));
        int id=genes.require("gene_id"), symbol=genes.require("gene_name"), genome=genes.require("genome");
        var ids=new HashSet<String>();
        try (var writer=Files.newBufferedWriter(dir.resolve("genes.tsv"))) {
            for (var row:genes.rows) {
                if (!ids.add(label(row,id))) throw new IOException("Duplicate gene_id");
                label(row,symbol);
                label(row,genome);
                writer.write(String.join("\t",row)+"\n");
            }
        }
        if (id!=1 || symbol!=2) warnings.add("WARNING. Preserved original gene columns. P085's later gene join "
                +"expects ID and symbol in columns 2 and 3. Check the schema before using downstream code.");
        var cells=read(files.get("cells"));
        int bc=cells.require("cell_barcode","bc_index","bc_wells");
        int sample=select==null?cells.oneOf("sample"):cells.require("sample"), species=cells.oneOf("species");
        int tscp=cells.oneOf("tscp_count","umi_count"), geneCount=cells.oneOf("gene_count");
        if (sample<0) warnings.add("WARNING. No sample column. Summary pools all cells under an empty label.");
        if (select!=null) warnings.add("WARNING. Sample selection limits matrix.mtx and barcodes.tsv only. "
                +"All metric tables describe the complete input.");
        int n=cells.rows.size();
        var keep=new boolean[n];
        var barcodes=new HashSet<String>();
        long kept=0;
        try (var writer=Files.newBufferedWriter(dir.resolve("barcodes.tsv"))) {
            for (int i=0;i<n;i++) {
                var row=cells.rows.get(i);
                String code=label(row,bc), name=label(row,sample);
                if (!barcodes.add(code)) throw new IOException("Duplicate cell barcode. Process sublibraries separately");
                keep[i]=select==null || select.equals(name);
                if (keep[i]) { writer.write(code+"\n"); kept++; }
            }
        }
        var metrics=SplitPipeMatrix.convert(files.get("matrix"),dir.resolve("matrix.mtx"),keep,ids.size());
        long counts=0,positive=0,probable=0,badDepth=0,badDetected=0;
        var bySample=new LinkedHashMap<String,Sample>();
        Integer[] order=new Integer[n];
        try (var writer=Files.newBufferedWriter(dir.resolve("cells.tsv"))) {
            writer.write("barcode\tsample\tspecies\tmolecules\tdetected\tat_least_1000\n");
            for (int i=0;i<n;i++) {
                order[i]=i;
                var row=cells.rows.get(i);
                String name=label(row,sample);
                long depth=metrics.molecules()[i];
                int detected=metrics.detected()[i];
                if (different(row,tscp,depth)) badDepth++;
                if (different(row,geneCount,detected)) badDetected++;
                counts=Math.addExact(counts,depth);
                positive+=detected;
                if (depth>=1000) probable++;
                bySample.computeIfAbsent(name,k->new Sample()).add(depth,detected);
                writer.write(row.get(bc)+"\t"+name+"\t"+label(row,species)+"\t"+depth+"\t"+detected+"\t"+(depth>=1000)+"\n");
            }
        }
        if (badDepth+badDetected>0) warnings.add("WARNING. Metadata disagrees with matrix for "+badDepth
                +" molecule totals and "+badDetected+" detected gene counts. Check file order and versions. "
                +"All metrics use matrix values.");
        if (metrics.entries()>positive) warnings.add("WARNING. Preserved "+(metrics.entries()-positive)
                +" explicit zero entries in the input transpose. Detections count positive values only.");
        if (probable==n) warnings.add("WARNING. All cells pass 1000 molecules. No first below-threshold rank. "
                +"Check whether the matrix was already filtered.");
        try (var writer=Files.newBufferedWriter(dir.resolve("features.tsv"))) {
            writer.write("gene_id\tgene_name\tgenome\tmolecules\tdetected_cells\n");
            for (int i=0;i<genes.rows.size();i++) {
                var row=genes.rows.get(i);
                writer.write(row.get(id)+"\t"+row.get(symbol)+"\t"+row.get(genome)+"\t"
                        +metrics.geneTotals()[i]+"\t"+metrics.cellsPerGene()[i]+"\n");
            }
        }
        try (var writer=Files.newBufferedWriter(dir.resolve("samples.tsv"))) {
            writer.write("sample\tcells\tmolecules\tmedian_molecules\tmedian_genes\tat_least_1000\n");
            for (var entry:bySample.entrySet()) {
                Sample s=entry.getValue();
                writer.write(entry.getKey()+"\t"+s.depth.size()+"\t"+s.total+"\t"+median(s.depth)
                        +"\t"+median(s.detected)+"\t"+s.probable+"\n");
            }
        }
        Arrays.sort(order,Comparator.comparingLong((Integer i)->metrics.molecules()[i]).reversed());
        try (var writer=Files.newBufferedWriter(dir.resolve("knee.tsv"))) {
            writer.write("rank\tbarcode\tmolecules\n");
            for (int i=0;i<n;i++) {
                int index=order[i];
                writer.write(i+"\t"+cells.rows.get(index).get(bc)+"\t"+metrics.molecules()[index]+"\n");
            }
        }
        var totals=new LinkedHashMap<String,Long>();
        totals.put("cells",(long)n);
        totals.put("genes",(long)ids.size());
        totals.put("samples",(long)bySample.size());
        totals.put("entries",metrics.entries());
        totals.put("positive_entries",positive);
        totals.put("molecules",counts);
        totals.put("at_least_1000",probable);
        totals.put("gene_count_mismatches",badDetected);
        totals.put("molecule_count_mismatches",badDepth);
        totals.put("output_entries",metrics.retainedEntries());
        totals.put("output_rows",kept);
        return totals;
    }
}
