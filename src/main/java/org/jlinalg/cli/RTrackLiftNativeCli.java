/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

/** Tabular GRanges to GRangesList mapping following rtracklayer::liftOver. */
public final class RTrackLiftNativeCli {
    private RTrackLiftNativeCli() {}

    public static final String HELP = """
        liftover-r ranges --chain FILE --input FILE [--exclude TEXT|none] --out NEW
        TSV: id, chrom, start, end, strand (+, -, or *), optional metadata.
        Coordinates are one-based and closed. For a zero-width interval use end=start-1.
        Supply the chain in input-to-output assembly direction. Default import excludes contig names
        containing '_' on either side. Use --exclude none to retain them. ranges.tsv contains
        all aligned block pieces; counts.tsv retains every input row, including zero hits.
        """;
    private static final List<String> REQUIRED = List.of("id","chrom","start","end","strand");
    private static final List<String> OUTPUT = List.of("input_row","id","hit","chrom","start","end","strand");
    private static final Set<String> RESERVED = Set.of("input_row","hit","mappings","seqnames","ranges","width",
            "element","seqlevels","seqlengths","isCircular","genome");
    private static final Set<String> STRANDS = Set.of("+","-","*");

    public static int run(String[] args, PrintStream out, PrintStream err) {
        if (Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        if (args.length == 0 || !args[0].equals("ranges")) {
            err.println("FAIL2. Specify liftover-r ranges --help.");
            return 2;
        }
        try {
            var options = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length), Set.of("input","chain","exclude","out"));
            return VariantScoreAnalysis.execute("liftover-r","ranges",options,out,err,(work,manifest,warnings) -> {
                Path input = Path.of(FollowupSupport.required(options,"input"));
                Path chain = Path.of(FollowupSupport.required(options,"chain"));
                if (!Files.isRegularFile(chain)) throw new VariantScoreAnalysis.Unavailable("Supply an input-to-output UCSC chain: " + chain);
                String exclude = options.getOrDefault("exclude","_");
                if (exclude.isEmpty()) throw new IOException("Use --exclude none to include every contig");
                var mapping = RTrackLiftChain.read(chain, exclude.equals("none") ? null : exclude);
                lift(input,mapping,work,manifest,warnings);
                manifest.put("chain_sha256", FollowupSupport.hash(chain));
                manifest.put("chain_exclusion", exclude);
                manifest.put("chain_headers", mapping.chains());
                manifest.put("excluded_chain_headers", mapping.excludedChains());
                manifest.put("retained_chain_blocks", mapping.blocks());
            });
        } catch (Exception e) {
            err.println("FAIL2. " + e.getMessage() + ". See liftover-r ranges --help.");
            return 2;
        }
    }

    private record Schema(List<String> columns, int id, int chrom, int start, int end, int strand, List<Integer> metadata) {
        static Schema read(BufferedReader reader) throws IOException {
            String line = reader.readLine();
            if (line == null) throw new IOException("Missing range-table header");
            var cols = Arrays.asList(line.replaceFirst("^\uFEFF","").split("\t",-1));
            if (!cols.containsAll(REQUIRED) || cols.stream().anyMatch(String::isBlank) || new HashSet<>(cols).size() != cols.size())
                throw new IOException("Use unique headers including " + String.join(", ",REQUIRED));
            var extra = new ArrayList<Integer>();
            for (int i=0; i<cols.size(); i++) {
                if (RESERVED.contains(cols.get(i))) throw new IOException("Reserved metadata column " + cols.get(i));
                if (!REQUIRED.contains(cols.get(i))) extra.add(i);
            }
            return new Schema(cols,cols.indexOf("id"),cols.indexOf("chrom"),cols.indexOf("start"),
                    cols.indexOf("end"),cols.indexOf("strand"),extra);
        }
        String[] split(String line, long row) throws IOException {
            String[] v = line.split("\t",-1);
            if (v.length != columns.size() || v[chrom].isEmpty()) throw new IOException("Invalid field count or chromosome at input row " + row);
            return v;
        }
    }

    private static int coord(String text,long row) throws IOException {
        try { return Integer.parseInt(text); }
        catch (NumberFormatException e) { throw new IOException("Expected an integer coordinate at input row " + row); }
    }

    private static void lift(Path input,RTrackLiftChain.Loaded chain,Path work,Map<String,Object> manifest,List<String> warnings) throws IOException {
        if (!Files.isRegularFile(input)) throw new IOException("Supply a readable input ranges table: " + input);
        long size = Files.size(input);
        var modified = Files.getLastModifiedTime(input);
        Map<String,Long> perChrom = new HashMap<>();
        Schema schema;
        long count = 0;
        try (var reader = FollowupSupport.textReader(input)) {
            schema = Schema.read(reader);
            for (String line; (line=reader.readLine())!=null;) {
                if (line.isBlank()) continue;
                String[] v = schema.split(line,++count);
                perChrom.merge(v[schema.chrom()],1L,Long::sum);
            }
        }
        long mapped=0, multiple=0, unlisted=0, outputs=0, row=0;
        try (var reader = FollowupSupport.textReader(input);
             var lifted = Files.newBufferedWriter(work.resolve("ranges.tsv"));
             var counts = Files.newBufferedWriter(work.resolve("counts.tsv"))) {
            if (!schema.equals(Schema.read(reader))) throw new IOException("Range table changed while reading");
            var header = new ArrayList<>(OUTPUT);
            schema.metadata().forEach(i -> header.add(schema.columns().get(i)));
            lifted.write(String.join("\t",header) + "\n");
            counts.write("input_row\tid\tmappings\n");
            for (String line; (line=reader.readLine())!=null;) {
                if (line.isBlank()) continue;
                String[] v = schema.split(line,++row);
                int start = coord(v[schema.start()],row);
                int end = coord(v[schema.end()],row);
                String strand = v[schema.strand()];
                if (start<1 || end<start-1 || !STRANDS.contains(strand))
                    throw new IOException("Invalid one-based interval or strand at input row " + row);
                String chrom = v[schema.chrom()];
                var tree = chain.indexes().get(chrom);
                if (tree==null) unlisted++;
                List<RTrackLiftChain.Block> hits = tree==null ? List.of() : tree.hits(start,end,perChrom.get(chrom));
                counts.write(row+"\t"+v[schema.id()]+"\t"+hits.size()+"\n");
                if (hits.isEmpty()) continue;
                mapped++;
                if (hits.size()>1) multiple++;
                int rank=0;
                for (var block : hits) {
                    int a = Math.max(start,block.start());
                    int b = Math.min(end,block.end());
                    int left = block.mappedStart(a,b);
                    int right = Math.toIntExact((long)left+b-a);
                    String outputStrand = strand;
                    if (block.reversed() && !strand.equals("*")) outputStrand = strand.equals("+") ? "-" : "+";
                    lifted.write(row+"\t"+v[schema.id()]+"\t"+(++rank)+"\t"+block.chrom()+"\t"+left+"\t"+right+"\t"+outputStrand);
                    for (int i : schema.metadata()) lifted.write("\t"+v[i]);
                    lifted.write("\n");
                }
                outputs += hits.size();
            }
        }
        if (row!=count || Files.size(input)!=size || !Files.getLastModifiedTime(input).equals(modified))
            throw new IOException("The ranges table changed during the two-pass read");
        if (unlisted>0) warnings.add(unlisted+" input rows had a sequence name absent from the imported chain. They have zero mappings in counts.tsv.");
        manifest.put("input_ranges",count);
        manifest.put("mapped_inputs",mapped);
        manifest.put("unmapped_inputs",count-mapped);
        manifest.put("inputs_with_multiple_blocks",multiple);
        manifest.put("output_block_ranges",outputs);
    }
}
