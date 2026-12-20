/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.math.BigDecimal;
import java.math.RoundingMode;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPInputStream;

/** Human structural-variant site grouping following the pinned svimmer v0.1 scripts. */
final class SvimmerMerge {
    record Stats(long inputRecords, long sites, long ties) {}
    private record Pair(int begin, int end) {}
    private record Call(Pair pair, String type, String id, String ref, String alt, String info) {}
    private static final Comparator<Call> ORDER = Comparator.comparingInt((Call v) -> v.pair.begin)
            .thenComparingInt(v -> v.pair.end);
    private static final String COLUMNS = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO";
    private static final int RANGE = 10_000;

    private final int distance, sizeDifference;
    private final boolean ids, ignoreTypes, join;
    private final List<String> warnings;
    private final StringBuilder header = new StringBuilder();
    private long inputRecords, sites, ties, aliases, missingLength, oldAnnotations, untyped, unmatched;
    private boolean sawSamples;

    private SvimmerMerge(int maxDistance, int maxSizeDifference, boolean ids, boolean ignoreTypes,
                         boolean join, List<String> warnings) {
        distance = maxDistance;
        sizeDifference = maxSizeDifference < 0 ? 400_000_000 : maxSizeDifference;
        this.ids = ids;
        this.ignoreTypes = ignoreTypes;
        this.join = join;
        this.warnings = warnings;
    }

    static Stats merge(List<Path> inputs, List<String> chromosomes, Path newVcf, int maxDistance,
                       int maxSizeDifference, boolean ids, boolean ignoreTypes, boolean join,
                       List<String> warnings) throws IOException {
        if (inputs.isEmpty() || chromosomes.isEmpty() || maxDistance < 0)
            throw new IOException("Supply VCF inputs, chromosomes and a nonnegative maximum distance.");
        if (Files.exists(newVcf,LinkOption.NOFOLLOW_LINKS)) throw new IOException("Choose a new output VCF.");
        var run = new SvimmerMerge(maxDistance,maxSizeDifference,ids,ignoreTypes,join,warnings);
        var groups = new LinkedHashMap<String,Chromosome>();
        for (String chrom : chromosomes) {
            if (!token(chrom) || chrom.equals(".") || chrom.startsWith("#")
                    || groups.putIfAbsent(chrom,run.new Chromosome()) != null)
                throw new IOException("Supply distinct chromosome names without whitespace.");
        }
        for (int i = 0; i < inputs.size(); i++) run.read(inputs.get(i),i+1,groups);
        try (var out = Files.newBufferedWriter(newVcf,StandardCharsets.UTF_8,StandardOpenOption.CREATE_NEW)) {
            run.writeHeader(out);
            for (var entry : groups.entrySet()) entry.getValue().emit(entry.getKey(),out);
        }
        run.report();
        if (maxSizeDifference < 0) warnings.add("svimmer v0.1 substitutes 400000000 for a negative maximum size difference.");
        return new Stats(run.inputRecords,run.sites,run.ties);
    }

    private static boolean token(String s) {
        return s != null && !s.isEmpty() && s.chars().noneMatch(c -> Character.isWhitespace(c)
                || Character.isISOControl(c) || c == '\ufeff' || c == '\ufffd');
    }

    private static IOException invalid(int file,long line,String reason) {
        return new IOException("VCF input " + file + " line " + line + ". " + reason);
    }

    private void read(Path input, int file, Map<String,Chromosome> groups) throws IOException {
        Map<String,List<Call>> selected = new HashMap<>();
        // Identify gzip/BGZF by magic, including files without a conventional suffix.
        try (var stream = new BufferedInputStream(Files.newInputStream(input))) {
            stream.mark(2);
            boolean compressed = stream.read() == 0x1f && stream.read() == 0x8b;
            stream.reset();
            InputStream bytes = compressed ? new GZIPInputStream(stream,65536) : stream;
            try (var reader = new BufferedReader(new InputStreamReader(bytes,StandardCharsets.UTF_8.newDecoder()))) {
                int columns = 0;
                long line = 0;
                for (String row; (row = reader.readLine()) != null;) {
                    line++;
                    if (row.isEmpty() || row.chars().anyMatch(c -> (c != '\t' && Character.isISOControl(c))
                            || c == '\ufeff' || c == '\ufffd' || c == '\u2028' || c == '\u2029'))
                        throw invalid(file,line,"Remove blank rows or invalid control characters.");
                    if (line == 1 && !row.matches("##fileformat=VCFv4\\.[0-9]+"))
                        throw invalid(file,line,"Expected a VCFv4 fileformat declaration.");
                    if (columns == 0) {
                        if (row.startsWith("##")) {
                            int eq = row.indexOf('=');
                            if (eq < 3 || !token(row.substring(2,eq)) || (line > 1 && row.startsWith("##fileformat=")))
                                throw invalid(file,line,"Invalid metadata declaration.");
                            if (file == 1) header.append(row).append('\n');
                        } else if (row.equals(COLUMNS)) columns = 8;
                        else {
                            if (!row.startsWith(COLUMNS + "\tFORMAT\t")) throw invalid(file,line,"Check the #CHROM header.");
                            String[] names = row.split("\t",-1);
                            var seen = new HashSet<String>();
                            for (int i = 9; i < names.length; i++)
                                if (!token(names[i]) || !seen.add(names[i]))
                                    throw invalid(file,line,"Blank or duplicate sample column.");
                            columns = names.length;
                            sawSamples = true;
                        }
                        continue;
                    }
                    if (row.startsWith("#") || row.startsWith("\t") || row.endsWith("\t") || row.contains("\t\t")
                            || row.chars().filter(c -> c == '\t').count() != columns-1)
                        throw invalid(file,line,"Check the number of VCF fields and replace empty values with dots.");
                    String[] f = row.split("\t",9);
                    for (int i = 0; i < 8; i++)
                        if (!token(f[i])) throw invalid(file,line,"Unexpected whitespace in a site field.");
                    int pos = coordinate(f[1],file,line);
                    if (f[0].equals(".")) throw invalid(file,line,"Missing chromosome.");
                    if (!groups.containsKey(f[0])) continue;
                    selected.computeIfAbsent(f[0],k -> new ArrayList<>()).add(call(f,pos,file,line));
                    inputRecords++;
                }
                if (columns == 0) throw invalid(file,line,"Missing #CHROM header.");
            }
        } catch (NoSuchFileException ex) {
            throw new NoSuchFileException("Missing VCF input " + file);
        } catch (AccessDeniedException ex) {
            throw new AccessDeniedException("Cannot read VCF input " + file);
        } catch (IOException ex) {
            if (ex.getMessage() != null && ex.getMessage().startsWith("VCF input ")) throw ex;
            throw new IOException("Cannot read VCF input " + file + ". Check UTF-8 encoding and compression.",ex);
        }
        for (var e : groups.entrySet()) {
            List<Call> calls = selected.get(e.getKey());
            if (calls == null) warnings.add("Requested chromosome " + e.getKey() + " absent from VCF input " + file
                    + ". Skipped this chromosome for that input. Check contig naming.");
            else e.getValue().accept(calls,file == 1);
        }
    }

    private static int coordinate(String value,int file,long line) throws IOException {
        if (!value.isEmpty() && value.chars().allMatch(c -> c >= '0' && c <= '9')) {
            try {
                int n = Integer.parseInt(value);
                if (n > 0) return n;
            } catch (NumberFormatException ignored) {}
        }
        throw invalid(file,line,"Expected a positive integer POS or deletion END.");
    }

    private Call call(String[] fields,int begin,int file,long line) throws IOException {
        String info = fields[7];
        var values = new HashMap<String,String>();
        for (String item : info.split(";",-1)) {
            int eq = item.indexOf('=');
            if (eq == 0 || eq != item.lastIndexOf('=')) throw invalid(file,line,"Invalid INFO key or value.");
            if (eq < 0) values.put(item,"");
            else values.put(item.substring(0,eq),item.substring(eq+1));
        }
        String type = values.getOrDefault("SVTYPE","");
        String normalized = switch (type) {
            case "DEL_ALU","DEL_LINE1" -> "DEL";
            case "ALU","LINE1","SVA","DUP","CNV","INVDUP","INV" -> "INS";
            case "TRA" -> "BND";
            case "UNK","DEL","BND","INS" -> type;
            default -> {
                if (!ignoreTypes) throw invalid(file,line,"Missing or unsupported SVTYPE. Check the caller's type labels.");
                untyped++;
                yield "UNK";
            }
        };
        if (!normalized.equals(type) && !normalized.equals("UNK")) aliases++;
        int end = begin;
        if (normalized.equals("DEL")) {
            if (values.containsKey("END")) {
                end = coordinate(values.get("END"),file,line);
                if (end < begin) throw invalid(file,line,"Deletion END precedes POS.");
            } else if (values.containsKey("SVSIZE") || values.containsKey("SVLEN")) {
                String size = values.getOrDefault("SVSIZE",values.get("SVLEN"));
                try {
                    long n = Long.parseLong(size);
                    if (n == Long.MIN_VALUE || Math.abs(n) > Integer.MAX_VALUE - begin)
                        throw new NumberFormatException();
                    end += (int)Math.abs(n);
                } catch (NumberFormatException ex) {
                    throw invalid(file,line,"Check deletion SVSIZE or SVLEN and the resulting end coordinate.");
                }
            } else missingLength++;
        }
        // v0.1 removes only the exact semicolon-terminated token, not a final
        // unsuffixed value. Aliases change grouping only, never the original INFO.
        if (values.containsKey("NUM_MERGED_SVS") || values.containsKey("NUM_JOINED_SVS")
                || values.containsKey("STDDEV_POS") || values.containsKey("MERGED_IDS")) oldAnnotations++;
        if (!join && values.containsKey("NUM_MERGED_SVS"))
            info = info.replace("NUM_MERGED_SVS=" + values.get("NUM_MERGED_SVS") + ";","");
        if (values.containsKey("STDDEV_POS"))
            info = info.replace("STDDEV_POS=" + values.get("STDDEV_POS") + ";","");
        return new Call(new Pair(begin,end),ignoreTypes ? "UNK" : normalized,
                ids ? fields[2] : "",fields[3],fields[4],info);
    }

    private final class Chromosome {
        final List<Call> calls = new ArrayList<>();
        final List<Group> store = new ArrayList<>();
        final NavigableMap<Integer,List<Group>> anchors = new TreeMap<>();

        void accept(List<Call> file,boolean first) {
            if (!join) {
                calls.addAll(file);
            } else if (first) {
                // Every first-file row remains a separate anchor, in its original order.
                for (Call call : file) {
                    var group = new Group(call);
                    store.add(group);
                    anchors.computeIfAbsent(call.pair.begin,k -> new ArrayList<>()).add(group);
                }
            } else {
                file.sort(ORDER);
                for (Call call : file) {
                    int pos = call.pair.begin;
                    int upper = (int)Math.min((long)pos+RANGE,Integer.MAX_VALUE);
                    boolean matched = false;
                    // Every eligible group includes its original anchor within 10 kb.
                    // Update all such groups independently. Later calls can match
                    // through a previously joined member of the same group.
                    for (var list : anchors.subMap(pos-RANGE,true,upper,true).values())
                        for (Group group : list) if (group.tryAdd(call)) matched = true;
                    if (!matched) unmatched++;
                }
            }
        }

        private void mergeOne(Call call) {
            for (int i = store.size()-1; i >= 0; i--) {
                Group g = store.get(i);
                // Preserve the upstream reverse search and its early stop, even
                // though group maxima need not have the same order as their seeds.
                if ((long)g.max + distance + 1000 < call.pair.begin) break;
                if (g.tryAdd(call)) return;
            }
            store.add(new Group(call));
        }

        void emit(String chrom,Writer out) throws IOException {
            if (!join) {
                calls.sort(ORDER);
                for (Call call : calls) mergeOne(call);
                calls.clear();
            }
            for (Group group : store) group.finish();
            if (!join) store.sort(Comparator.comparing(g -> g.representative,ORDER));
            for (Group group : store) group.emit(chrom,out);
            sites += store.size();
            store.clear();
            anchors.clear();
        }
    }

    private final class Group {
        final List<Call> members = new ArrayList<>();
        final Set<Pair> unique = new LinkedHashSet<>();
        Call representative;
        int min,max;
        String deviations;

        Group(Call seed) {
            representative = seed;
            min = max = seed.pair.begin;
            members.add(seed);
            unique.add(seed.pair);
        }

        boolean tryAdd(Call next) {
            Pair p = next.pair;
            if (!representative.type.equals(next.type) || Math.abs(p.begin-min) > RANGE
                    || Math.abs(p.begin-max) > RANGE) return false;
            boolean match = false;
            for (Pair q : unique) {
                if (Math.abs(p.begin-q.begin) <= distance && Math.abs(p.end-q.end) <= distance
                        && Math.abs((p.end-p.begin) - (q.end-q.begin)) <= sizeDifference) {
                    match = true;
                    break;
                }
            }
            if (!match) return false;
            min = Math.min(min,p.begin);
            max = Math.max(max,p.begin);
            members.add(next);
            unique.add(p);
            return true;
        }

        void finish() {
            int[] starts = new int[members.size()], ends = new int[members.size()];
            for (int i = 0; i < starts.length; i++) {
                Pair p = members.get(i).pair;
                starts[i] = p.begin;
                ends[i] = p.end;
            }
            if (!join) {
                int index = SvimmerTie.representative(starts,ends);
                if (index < 0) {
                    ties++;
                    index = ~index;
                }
                representative = members.get(index);
            }
            deviations = deviation(starts) + "," + deviation(ends);
        }

        void emit(String chrom,Writer out) throws IOException {
            Call r = representative;
            out.write(chrom + "\t" + r.pair.begin + "\t.\t" + r.ref + "\t" + r.alt + "\t0\t.\t");
            if (!r.info.isEmpty()) out.write(r.info + ";");
            if (ids) {
                out.write("MERGED_IDS=");
                for (int i = 0; i < members.size(); i++) {
                    if (i > 0) out.write(",");
                    out.write(members.get(i).id);
                }
                out.write(";");
            }
            out.write((join ? "NUM_JOINED_SVS=" : "NUM_MERGED_SVS=") + members.size()
                    + ";STDDEV_POS=" + deviations + "\n");
        }
    }

    // utilities.py uses n-1 despite the population label. CPython 3.12 sums
    // squared deviations with compensation and formats the binary value to %.2f.
    private static String deviation(int[] x) {
        if (x.length < 2) return "0.00";
        long total = 0;
        for (int v : x) total += v;
        double mean = (double)total / x.length;
        double sum = 0.0, correction = 0.0;
        for (int v : x) {
            double square = Math.pow(v-mean,2.0);
            double next = sum + square;
            correction += sum >= square ? (sum-next) + square : (square-next) + sum;
            sum = next;
        }
        double sd = Math.pow((sum+correction)/(x.length-1),0.5);
        return new BigDecimal(sd).setScale(2,RoundingMode.HALF_EVEN).toPlainString();
    }

    private void writeHeader(Writer out) throws IOException {
        out.write(header.toString());
        if (ids) out.write("##INFO=<ID=MERGED_IDS,Number=.,Type=String,Description=\"List of merged or joined variant IDs.\">\n");
        if (join) out.write("##INFO=<ID=NUM_JOINED_SVS,Number=1,Type=Integer,Description=\"Number of joined SVs.\">\n");
        else out.write("##INFO=<ID=NUM_MERGED_SVS,Number=1,Type=Integer,Description=\"Number of merged SVs.\">\n");
        out.write("##INFO=<ID=STDDEV_POS,Number=2,Type=Integer,Description=\"Std. dev of begin and end positions.\">\n");
        out.write(COLUMNS + "\n");
    }

    private void report() {
        if (sites == 0) warnings.add("NO_RESULT. Check the requested chromosomes and the first input in join mode.");
        else warnings.add("svimmer v0.1 declares STDDEV_POS as Type=Integer but writes decimal sample standard deviations. "
                + "It sets ID and FILTER to dot and QUAL to zero. Review these fields before downstream use.");
        if (sawSamples) warnings.add("The sites file omits FORMAT and sample columns. Keep the original genotypes separately.");
        if (ties > 0) warnings.add(ties + " groups had tied most frequent coordinate pairs. "
                + "Representatives follow 64-bit CPython 3.12 set order and can differ across runtimes.");
        if (aliases > 0) warnings.add(aliases + " SVTYPE aliases were grouped using v0.1 rules, including INV as INS. "
                + "Representative INFO retains the original label. Only deletions use the second breakpoint.");
        if (ignoreTypes) warnings.add("SV type comparisons disabled. " + untyped + " records had missing or unrecognized SVTYPE. "
                + "Check cross-type matches before interpretation.");
        if (missingLength > 0) warnings.add(missingLength + " deletion records lacked END, SVSIZE and SVLEN. "
                + "v0.1 uses POS as the end. Review the original site information.");
        if (oldAnnotations > 0) warnings.add("Existing svimmer annotations found. The original semicolon-based "
                + "cleanup can leave duplicate INFO fields. Check the original inputs.");
        if (join) warnings.add("Join counts include the first-file anchor. A record may join several anchors. "
                + unmatched + " unmatched later records were omitted.");
    }
}
