/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.FollowupSupport.required;

/** Sample filtering before LD calculation in R003 and R010. */
final class QctoolCli {
    private QctoolCli() {}

    private static final String HELP = """
            qctool subset --bgen REGION.bgen --include IDS.txt --out NEW
              [--sample OXFORD.sample] [--draw COUNT --seed INTEGER] [--compression zlib|zstd|none]
            Extract a reference panel in BGEN order. Supply unique whitespace-separated ID_1
            values without a header. Use an Oxford sample file when BGEN lacks embedded identifiers.
            Select ancestry, relatedness and sex eligibility before an optional seeded draw.
            Preserves Layout 2 probability precision. See docs/qctool.md for scope.
            SKIP3. Restore missing files. FAIL2. Correct IDs, format or requested size.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            if (!args[0].equals("subset")) throw new IllegalArgumentException("Use qctool subset");
            var options = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),
                    Set.of("bgen","include","sample","draw","seed","compression","out"));
            return VariantScoreAnalysis.execute("qctool","subset",options,out,err,
                    (dir,m,w) -> extract(options,dir,m));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". Check qctool --help.");
            return 2;
        }
    }

    static List<String> oxford(Path file) throws IOException {
        try (var in = FollowupSupport.textReader(file)) {
            String head = in.readLine(), types = in.readLine();
            if (head==null || types==null) throw new IOException("Missing Oxford sample headers");
            String[] columns = head.strip().split("\\s+"), codes = types.strip().split("\\s+");
            if (!columns[0].equals("ID_1") || !codes[0].equals("0") || columns.length!=codes.length)
                throw new IOException("Expected Oxford ID_1 header and matching type row starting with 0");
            List<String> ids = new ArrayList<>();
            for (String line; (line=in.readLine())!=null;) {
                String[] row = line.strip().split("\\s+");
                if (row.length!=columns.length) throw new IOException("Ragged Oxford sample file");
                ids.add(row[0]);
            }
            return ids;
        }
    }

    static void checkIds(List<String> ids, List<String> supplied) throws IOException {
        Set<String> unique = new HashSet<>();
        for (String id : ids) {
            if (id.isBlank() || id.codePoints().anyMatch(c -> Character.isWhitespace(c) || Character.isISOControl(c))
                    || !unique.add(id))
                throw new IOException("Use unique nonblank identifiers without whitespace");
        }
        if (ids.isEmpty() || supplied!=null && !ids.equals(supplied))
            throw new IOException("Match BGEN and Oxford IDs in identical input order");
    }

    private static int[] select(List<String> ids, Path path, Map<String,String> opts,
                                Map<String,Object> meta) throws IOException {
        var eligible = new HashSet<String>();
        try (var in = FollowupSupport.textReader(path)) {
            for (String line; (line=in.readLine())!=null;) {
                if (line.isBlank()) continue;
                for (String id : line.strip().split("\\s+"))
                    if (!eligible.add(id)) throw new IOException("Remove duplicate IDs from the eligibility list");
            }
        }
        int n = eligible.size();
        if (n==0) throw new IOException("Empty eligibility list");
        int[] positions = new int[n];
        int count = 0;
        for (int i=0; i<ids.size(); i++) if (eligible.contains(ids.get(i))) positions[count++]=i;
        if (count!=n) throw new IOException((n-count)+" requested IDs absent. Check ID_1 and remove any header");
        meta.put("eligible",n);
        if (opts.containsKey("draw")!=opts.containsKey("seed"))
            throw new IOException("Supply both --draw and --seed, or omit both");
        if (!opts.containsKey("draw")) return positions;
        int size = Integer.parseInt(required(opts,"draw"));
        long seed = Long.parseLong(required(opts,"seed"));
        if (size<1 || size>n) throw new IOException("Choose a draw size from 1 to "+n);
        var rng = new Random(seed);
        for (int i=0; i<size; i++) {
            int j = i + rng.nextInt(n-i);
            int tmp = positions[i];
            positions[i]=positions[j];
            positions[j]=tmp;
        }
        Arrays.sort(positions,0,size);
        meta.put("draw",size);
        meta.put("seed",Long.toString(seed));
        meta.put("sampler","java.util.Random partial Fisher-Yates over eligible samples in source order");
        return Arrays.copyOf(positions,size);
    }

    private static void extract(Map<String,String> opts, Path dir, Map<String,Object> meta) throws Exception {
        var bgen = input(opts,"bgen");
        var selection = input(opts,"include");
        var sample = opts.containsKey("sample") ? input(opts,"sample") : null;
        var supplied = sample==null ? null : oxford(sample.path());
        String encoding = opts.getOrDefault("compression","zlib");
        int compression = switch (encoding) {
            case "none" -> 0;
            case "zlib" -> 1;
            case "zstd" -> 2;
            default -> throw new IOException("Choose zlib, zstd or none for compression");
        };
        Path result = dir.resolve("panel.bgen");
        try (var in = new DataInputStream(new BufferedInputStream(Files.newInputStream(bgen.path())));
             var out = new DataOutputStream(new BufferedOutputStream(Files.newOutputStream(result)))) {
            var header = QctoolLayout.read(in,supplied);
            var ids = header.ids();
            checkIds(ids,supplied);
            int[] selected = select(ids,selection.path(),opts,meta);
            try (var panel = Files.newBufferedWriter(dir.resolve("panel.sample"));
                 var index = VariantScoreAnalysis.output(dir,"samples.tsv","id","source_index","panel_index")) {
                panel.write("ID_1 ID_2 missing\n0 0 0\n");
                for (int j=0; j<selected.length; j++) {
                    String id = ids.get(selected[j]);
                    panel.write(id+" "+id+" 0\n");
                    index.printRecord(id,selected[j]+1,j+1);
                }
            }
            QctoolLayout.writeHeader(header,selected,compression,out);
            for (int v=0; v<header.variants(); v++) {
                try {
                    QctoolLayout.subset(in,out,header,selected,compression);
                } catch (IOException e) {
                    throw new IOException("BGEN variant "+(v+1)+". "+(e instanceof EOFException ? "Truncated block" : e.getMessage()),e);
                }
            }
            if (in.read()!=-1) throw new IOException("Trailing data beyond the declared BGEN variant count");
            meta.put("input_samples",ids.size());
            meta.put("output_samples",selected.length);
            meta.put("variants",header.variants());
            meta.put("output_compression",encoding);
        }
        if (sample!=null) {
            meta.put("sample_sha256",sample.sha256());
            sample.check();
        }
        meta.put("bgen_sha256",bgen.sha256());
        meta.put("include_sha256",selection.sha256());
        meta.put("panel_sha256",FollowupSupport.hash(result));
        bgen.check();
        selection.check();
    }
}
