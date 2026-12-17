/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVRecord;

import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** SNPTracker 1.0 rsID mode on supplied dbSNP BCP resources. */
final class SnpTrackerCli {
    private SnpTrackerCli() {}

    private static final String HELP = """
            snptracker update --input GWAS.tsv [--id-column rsid] --merge RsMergeArch.bcp.gz
                              --coordinates SNPChrPosOnRef.bcp.gz --history SNPHistory.bcp.gz --out NEW
              Supply matched human dbSNP b151 resources for GRCh38 without column headers.
              Preserves original GWAS fields. Positions are updated by rsID and reported one-based.
              Review excluded.tsv and WARNINGS.md before using updated.tsv. Validate alleles separately.
              SKIP3. Restore missing local resources. FAIL2. Check field layout, identifiers and release.
            """;
    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || List.of(args).contains("--help")) { out.print(HELP); return 0; }
        try {
            if (!args[0].equals("update")) throw new IllegalArgumentException("Choose update");
            var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),
                    Set.of("input","merge","history","coordinates","id-column","out"));
            return VariantScoreAnalysis.execute("snptracker","update",opts,out,err,(dir,m,w) -> {
                Pin gwas = input(opts,"input"), merge = input(opts,"merge"),
                        history = input(opts,"history"), coordinates = input(opts,"coordinates");
                String column = opts.getOrDefault("id-column","rsid");
                m.put("input_sha256",gwas.sha256());
                m.put("merge_sha256",merge.sha256());
                m.put("history_sha256",history.sha256());
                m.put("coordinates_sha256",coordinates.sha256());
                m.put("id_column",column);
                m.put("position_basis",1);
                var queries = new HashMap<Integer,Integer>();
                try (var in = open(gwas.path(),column)) {
                    for (var row : in) queries.put(id(row,column),0);
                }
                if (queries.isEmpty()) throw new IOException("No input observations");
                m.put("distinct_queries",queries.size());
                resolve(merge,queries);
                var targets = new HashMap<Integer,Target>();
                for (int current : queries.values())
                    targets.computeIfAbsent(current,x -> new Target()).sources++;
                history(history,targets);
                positions(coordinates,targets,w);
                write(gwas,column,queries,targets,dir,m,w);
                for (var pin : List.of(gwas,merge,history,coordinates)) pin.check();
            });
        } catch (Exception ex) {
            err.println("FAIL2. "+ex.getMessage()+". See snptracker --help.");
            return 2;
        }
    }

    private static final class Target {
        int sources;
        boolean withdrawn;
        String chromosome;
        int bp;
        String exclude(boolean alias) {
            if (withdrawn && (alias || chromosome == null)) return "Deleted";
            if (chromosome == null) return "Invalid";
            if (SPECIAL.contains(chromosome)) return "chr_" + chromosome;
            if (bp == 0) return alias ? "NoCoord" : "NoCoord.";
            if (alias && sources > 1) return "DuplicatedRs";
            return null;
        }
    }

    private static final Set<String> SPECIAL = Set.of("Un","AltOnly","NotOn","Multi");

    private static int id(CSVRecord row, String column) throws IOException {
        String value = field(row,column);
        return integer(value, value.startsWith("rs") ? 2 : 0,value.length(),false,"GWAS",row.getRecordNumber());
    }

    private static int integer(String s, int start, int end, boolean zero, String file, long row) throws IOException {
        if (start < end && (s.charAt(start)!='0' || zero && start+1==end)) {
            long n = 0;
            for (int i=start; i<end; i++) {
                int digit = s.charAt(i)-'0';
                if (digit<0 || digit>9 || (n=n*10+digit)>Integer.MAX_VALUE) {
                    throw new IOException("Invalid integer in " + file + " at row " + row);
                }
            }
            return (int)n;
        }
        throw new IOException("Check numeric fields in " + file + " at row " + row);
    }

    private static int tab(String line, int from, String file, long row) throws IOException {
        int end = line.indexOf('\t',from);
        if (end<0) throw new IOException("Missing tab-separated fields in "+file+" at row "+row);
        return end;
    }

    private static int end(String line, int from) {
        int next = line.indexOf('\t',from);
        return next<0 ? line.length() : next;
    }

    // A primitive, sorted source-target index avoids boxing the full merge archive.
    private static void resolve(Pin pin, Map<Integer,Integer> queries) throws IOException {
        long[] pairs = new long[4096];
        int size = 0;
        try (var reader = FollowupSupport.textReader(pin.path())) {
            String line;
            while ((line=reader.readLine())!=null) {
                long row = size+1L;
                int split = tab(line,0,"merge",row);
                int source = integer(line,0,split,false,"merge",row);
                int second = tab(line,split+1,"merge",row);
                int from = second+1;
                for (int i=0; i<4; i++) from=tab(line,from,"merge",row)+1;
                int to = end(line,from);
                int next = from == to ? integer(line,split+1,second,false,"merge",row)
                        : integer(line,from,to,false,"merge",row);
                if (size == pairs.length) pairs = Arrays.copyOf(pairs,Math.addExact(size,size/2));
                pairs[size++] = ((long)source << 32) | next;
            }
        }
        Arrays.sort(pairs,0,size);
        for (int i=1; i<size; i++)
            if (pairs[i]>>>32 == pairs[i-1]>>>32)
                throw new IOException("Repeated source rs"+(pairs[i]>>>32)+" in merge file. Supply one mapping per source");
        for (var entry : queries.entrySet()) {
            int current = entry.getKey();
            int index = find(pairs,size,current);
            if (index >= 0) {
                int target = index;
                while (target >= 0) {
                    // Negative entries mark the active chain. A second visit is a cycle.
                    if (pairs[target]<0) throw new IOException("Cycle in merge file at rs"+current);
                    current = (int)pairs[target];
                    pairs[target] |= Long.MIN_VALUE;
                    target = find(pairs,size,current);
                }
                // Restore the sorted keys and compress the chain to its terminal ID.
                while (index >= 0 && pairs[index]<0) {
                    int next = (int)pairs[index];
                    pairs[index] = (pairs[index] & 0x7fffffff00000000L) | current;
                    index = find(pairs,size,next);
                }
            }
            entry.setValue(current);
        }
    }

    private static int find(long[] pairs, int size, int source) {
        int low=0, high=size-1;
        while (low<=high) {
            int mid = (low+high)>>>1, key = (int)(pairs[mid]>>>32) & Integer.MAX_VALUE;
            if (key == source) return mid;
            if (key < source) low = mid+1;
            else high = mid-1;
        }
        return -1;
    }

    private static void history(Pin pin, Map<Integer,Target> targets) throws IOException {
        try (var reader = FollowupSupport.textReader(pin.path())) {
            String line;
            long row = 0;
            while ((line=reader.readLine())!=null) {
                int first = tab(line,0,"history",++row);
                int id = integer(line,0,first,false,"history",row);
                int start = first+1;
                for (int i=0;i<3;i++) start=tab(line,start,"history",row)+1;
                Target t = targets.get(id);
                if (t != null && !line.substring(start,end(line,start)).contains("Re-activated")) t.withdrawn=true;
            }
        }
    }

    private static void positions(Pin pin, Map<Integer,Target> targets, List<String> warnings) throws IOException {
        long repeats=0;
        try (var reader = FollowupSupport.textReader(pin.path())) {
            String line;
            long row = 0;
            while ((line=reader.readLine())!=null) {
                int first = tab(line,0,"coordinates",++row);
                int id = integer(line,0,first,false,"coordinates",row);
                int second = tab(line,first+1,"coordinates",row);
                Target t = targets.get(id);
                if (t == null) continue;
                if (t.chromosome != null) repeats++;
                String chr = line.substring(first+1,second);
                if (chr.isBlank()) throw new IOException("Missing chromosome at coordinate row "+row);
                t.chromosome = chr;
                int start = second+1, stop = end(line,start);
                t.bp = SPECIAL.contains(chr) || start==stop ? 0 :
                        Math.incrementExact(integer(line,start,stop,true,"coordinates",row));
            }
        }
        if (repeats>0) warnings.add("Used the last placement for "+repeats+
                " repeated reference rows as in SNPTracker. Inspect the coordinate table for conflicting placements.");
    }

    private static String[] columns(List<String> input, String... prefix) throws IOException {
        var columns = new ArrayList<>(List.of(prefix));
        columns.addAll(input);
        if (new HashSet<>(columns).size()!=columns.size())
            throw new IOException("Rename input fields overlapping output columns "+Arrays.toString(prefix));
        return columns.toArray(String[]::new);
    }

    private static void write(Pin pin, String column, Map<Integer,Integer> queries,
                              Map<Integer,Target> targets, Path dir, Map<String,Object> m,
                              List<String> warnings) throws IOException {
        long mapped=0, merged=0, skipped=0;
        var reasons = new TreeMap<String,Long>();
        try (var table = open(pin.path(),column);
             var hits = output(dir,"updated.tsv",columns(table.getHeaderNames(),
                     "updated_chr","updated_rsid","updated_bp"));
             var misses = output(dir,"excluded.tsv",columns(table.getHeaderNames(),
                     "input_row","resolved_rsid","reason"))) {
            for (var r : table) {
                int original = id(r,column), current = queries.get(original);
                Target t = targets.get(current);
                String reason = t.exclude(original!=current);
                Object[] values = new Object[r.size()+3];
                values[1] = "rs"+current;
                for (int i=0;i<r.size();i++) values[i+3]=r.get(i);
                if (reason == null) {
                    values[0]=t.chromosome;
                    values[2]=t.bp;
                    hits.printRecord(values);
                    mapped++;
                    if (original!=current) merged++;
                } else {
                    values[0]=r.getRecordNumber();
                    values[2]=reason;
                    misses.printRecord(values);
                    skipped++;
                    reasons.merge(reason,1L,Long::sum);
                }
            }
        }
        m.put("mapped",mapped);
        m.put("merged_and_mapped",merged);
        m.put("excluded",skipped);
        if (skipped>0) warnings.add("Excluded "+skipped+" rows "+reasons+
                ". Review excluded.tsv and verify resource completeness before analysis.");
        if (mapped==0) warnings.add("NO MAPPED VARIANTS. Check input rsIDs and reference release. No variants are available for downstream use.");
        warnings.add("Confirm the supplied GRCh38 dbSNP release and verify allele orientation. Only coordinates and identifiers were updated.");
    }
}
