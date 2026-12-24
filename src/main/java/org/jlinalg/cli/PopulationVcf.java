/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.tribble.readers.TabixReader;
import java.io.IOException;
import java.math.BigDecimal;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.attribute.BasicFileAttributes;
import java.security.MessageDigest;
import java.util.*;
import java.util.regex.Pattern;
import org.jlinalg.cli.AnalysisFileSupport.Pin;
import org.jlinalg.cli.StudyRareSupport.Variant;
import static org.jlinalg.cli.PopulationFrequency.*;

/** Read requested coordinates once per physical panel, regardless of the number of populations. */
final class PopulationVcf {
    private static final Pattern INFO = Pattern.compile("^##INFO=<ID=([^,]+),Number=([^,]+),Type=([^,>]+).*");
    private final Map<String,NavigableMap<Integer,List<Variant>>> sites;
    private final List<Panel> populations;
    private final Map<String,Map<Variant,Hit>> results;
    private final Map<String,String> contigs = new HashMap<>();
    private final Map<String,String> cardinalities = new HashMap<>();
    private final Set<String> fields = new HashSet<>();
    private final Set<Variant> encountered = new HashSet<>();
    private final MessageDigest selected;
    private int columns;

    private PopulationVcf(Map<String,NavigableMap<Integer,List<Variant>>> sites, List<Panel> populations,
                          Map<String,Map<Variant,Hit>> results) throws Exception {
        this.sites = sites;
        this.populations = populations;
        this.results = results;
        selected = MessageDigest.getInstance("SHA-256");
        for (Panel p : populations) fields.addAll(List.of(p.ac(),p.an(),p.af()));
        fields.remove(".");
    }

    static Map<String,Map<Variant,Hit>> lookup(Set<Variant> variants, List<Panel> panels, String build,
                                               Map<String,Object> manifest) throws Exception {
        var sites = new TreeMap<String,NavigableMap<Integer,List<Variant>>>();
        for (Variant key : variants)
            sites.computeIfAbsent(key.chromosome(), k -> new TreeMap<>())
                    .computeIfAbsent((int)key.position(), k -> new ArrayList<>()).add(key);
        var results = new LinkedHashMap<String,Map<Variant,Hit>>();
        var files = new LinkedHashMap<Path,List<Panel>>();
        var metadata = new ArrayList<Map<String,Object>>();
        for (Panel p : panels) {
            files.computeIfAbsent(p.vcf(), k -> new ArrayList<>()).add(p);
            results.put(p.name(),new HashMap<>());
        }
        for (var group : files.values()) {
            var vcf = new PopulationVcf(sites,group,results);
            metadata.add(vcf.read(build));
            for (Variant key : variants) {
                Hit absent = Hit.missing(vcf.encountered.contains(key) ? "ALLELE_MISMATCH" : "NOT_FOUND");
                for (Panel p : group) results.get(p.name()).putIfAbsent(key,absent);
            }
        }
        manifest.put("reference_files",metadata);
        return results;
    }

    private Map<String,Object> read(String build) throws Exception {
        var meta = new LinkedHashMap<String,Object>();
        Panel first = populations.get(0);
        Path file = first.vcf();
        meta.put("populations",populations.stream().map(Panel::name).toList());
        if (first.index() != null) {
            var pin = Pin.read(first.index());
            var before = Files.readAttributes(file, BasicFileAttributes.class);
            if (!before.isRegularFile()) throw new IOException("Expected a local BGZF VCF");
            try (var reader = new TabixReader(file.toString(),pin.path().toString())) {
                header(reader::readLine,build);
                for (String name : reader.getChromosomes()) contig(name);
                for (var e : sites.entrySet()) {
                    String chr = contigs.get(e.getKey());
                    if (chr == null) continue;
                    int start = 0, end = 0;
                    for (int pos : e.getValue().keySet()) {
                        if (pos > (1 << 29)) throw new IOException("Position exceeds TBI coordinates. Use a sequential scan");
                        if (start > 0 && pos - end > 16384) {
                            query(reader,chr,start,end);
                            start = 0;
                        }
                        if (start == 0) start = pos;
                        end = pos;
                    }
                    if (start > 0) query(reader,chr,start,end);
                }
            }
            pin.check();
            var after = Files.readAttributes(file,BasicFileAttributes.class);
            if (before.size()!=after.size() || !Objects.equals(before.fileKey(),after.fileKey())
                    || !before.lastModifiedTime().equals(after.lastModifiedTime()))
                throw new IOException("Indexed VCF changed during lookup");
            meta.put("access","tabix");
            meta.put("tbi_sha256",pin.sha256());
            meta.put("vcf_bytes",before.size());
            meta.put("vcf_modified_utc",before.lastModifiedTime().toString());
        } else {
            var pin = Pin.read(file);
            try (var reader = FollowupSupport.textReader(file)) {
                header(reader::readLine,build);
                for (String row; (row=reader.readLine())!=null;) accept(row,null,0,0);
            }
            pin.check();
            meta.put("access","sequential");
            meta.put("vcf_sha256",pin.sha256());
        }
        meta.put("header_and_requested_sites_sha256",HexFormat.of().formatHex(selected.digest()));
        return meta;
    }

    private void query(TabixReader reader, String chr, int lo, int hi) throws IOException {
        var it = reader.query(chr,lo-1,hi);
        if (it != null) for (String row; (row=it.next())!=null;) accept(row,chr,lo,hi);
    }

    @FunctionalInterface private interface Lines { String next() throws IOException; }

    private void hash(String line) {
        selected.update(line.getBytes(StandardCharsets.UTF_8));
        selected.update((byte)'\n');
    }

    private void header(Lines in, String build) throws IOException {
        var types = new HashMap<String,String>();
        String line = in.next();
        if (line == null || !line.startsWith("##fileformat=VCFv4."))
            throw new IOException("Supply a VCF 4.x reference with INFO declarations");
        while (line != null && line.startsWith("##")) {
            hash(line);
            if (line.startsWith("##reference=") || line.startsWith("##assembly=")) {
                String ref = line.toLowerCase(Locale.ROOT);
                if (build.equals("GRCh37") ? ref.contains("grch38") || ref.contains("hg38")
                        : ref.contains("grch37") || ref.contains("hg19") || ref.contains("hs37d5"))
                    throw new IOException("VCF reference header conflicts with " + build);
            }
            var match = INFO.matcher(line);
            if (match.matches() && fields.contains(match.group(1))) {
                String tag = match.group(1);
                if (types.put(tag,match.group(3)) != null) throw new IOException("Duplicate INFO definition " + tag);
                cardinalities.put(tag,match.group(2));
            }
            line = in.next();
        }
        String start = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO";
        if (line == null || !(line.equals(start) || line.startsWith(start+"\tFORMAT\t")))
            throw new IOException("Missing VCF column header");
        hash(line);
        columns = line.split("\t",-1).length;
        for (Panel p : populations) {
            for (String tag : List.of(p.ac(),p.an(),p.af())) {
                if (tag.equals(".")) continue;
                String type = tag.equals(p.af()) ? "Float" : "Integer";
                String number = cardinalities.get(tag);
                if (!type.equals(types.get(tag)) || !("1".equals(number) || "A".equals(number)))
                    throw new IOException("Check INFO/" + tag + " for " + p.name() + ". Require Type=" + type
                            + " and Number=A or 1. Verify the selected release and population");
            }
        }
    }

    private String contig(String chr) throws IOException {
        String key = chr.startsWith("chr") ? chr.substring(3) : chr;
        if (!sites.containsKey(key)) return null;
        String name = contigs.putIfAbsent(key,chr);
        if (name != null && !chr.equals(name)) throw new IOException("Conflicting reference contigs " + name + " and " + chr);
        return key;
    }

    private void accept(String line, String expected, int lo, int hi) throws IOException {
        int first = line.indexOf('\t'), second = line.indexOf('\t',first+1);
        if (first < 1 || second <= first+1) throw new IOException("Malformed VCF coordinate");
        String raw = line.substring(0,first);
        if (expected != null && !raw.equals(expected)) throw new IOException("Check TBI contig alignment for " + expected);
        String chr = contig(raw);
        if (chr == null) return;
        int pos = Integer.parseInt(line,first+1,second,10);
        if (expected != null && (pos < lo || pos > hi)) return; // Tabix also returns overlapping indels.
        List<Variant> keys = sites.get(chr).get(pos);
        if (keys == null) return;
        String[] row = line.split("\t",9);
        if (row.length != Math.min(columns,9) || row[6].isBlank() || row[7].isBlank())
            throw new IOException("Malformed VCF at " + chr + ":" + pos);
        hash(String.join("\t",Arrays.copyOf(row,8)));
        encountered.addAll(keys);
        String[] alts = row[4].split(",",-1);
        var info = new HashMap<String,String>();
        for (String item : row[7].split(";")) {
            int eq = item.indexOf('=');
            String tag = eq < 0 ? item : item.substring(0,eq);
            if (!fields.contains(tag)) continue;
            if (eq < 1 || info.put(tag,item.substring(eq+1)) != null)
                throw new IOException("Malformed or duplicate INFO/" + tag + " at " + chr + ":" + pos);
        }
        for (Variant key : keys) {
            if (!key.reference().equals(row[3])) continue;
            for (int i = 0; i < alts.length; ++i) {
                if (!key.alternate().equals(alts[i])) continue;
                for (Panel p : populations) {
                    Hit hit = observation(p,info,row[6],i,alts.length,key);
                    if (results.get(p.name()).putIfAbsent(key,hit) != null)
                        throw new IOException("Ambiguous duplicate reference allele " + key + " for " + p.name());
                }
            }
        }
    }

    private String value(Map<String,String> info, String tag, int alt, int n, boolean isNumber,
                         Variant key) throws IOException {
        String raw = info.get(tag);
        if (raw == null || raw.equals(".")) return null;
        if ("1".equals(cardinalities.get(tag))) {
            if (!isNumber && n != 1 || raw.indexOf(',') >= 0)
                throw new IOException("Ambiguous scalar INFO/" + tag + " at " + key);
            return raw;
        }
        String[] values = raw.split(",",-1);
        if (values.length != n) throw new IOException("Expected " + n + " values in INFO/" + tag + " at " + key);
        return values[alt].equals(".") ? null : values[alt];
    }

    private static Long count(String token, Variant key) throws IOException {
        if (token == null) return null;
        if (token.matches("[0-9]{1,16}")) {
            long value = Long.parseLong(token);
            if (value <= 9_007_199_254_740_991L) return value;
        }
        throw new IOException("Invalid allele count or number at " + key);
    }

    private Hit observation(Panel p, Map<String,String> info, String filter, int i, int n, Variant key)
            throws IOException {
        Long ac = count(value(info,p.ac(),i,n,false,key),key);
        Long an = count(value(info,p.an(),i,n,true,key),key);
        if (ac != null && an != null && ac > an) throw new IOException("AC exceeds AN at " + key);
        String token = value(info,p.af(),i,n,false,key);
        Fraction af = token == null ? null : Fraction.of(probability(token,p.af() + " at " + key));
        if (p.af().equals(".") && ac != null && an != null && an > 0)
            af = new Fraction(BigDecimal.valueOf(ac), BigDecimal.valueOf(an));
        String status;
        if (!filter.equals("PASS")) status = filter.equals(".") ? "FILTER_UNKNOWN" : "FILTERED";
        else if (an != null && an == 0) status = "ZERO_AN";
        else if (af == null) status = "MISSING_FREQUENCY";
        else if (!p.ac().equals(".") && (ac == null || an == null)) status = "MISSING_COUNTS";
        else status = "OK";
        return new Hit(filter,ac,an,af,status,n>1);
    }
}
