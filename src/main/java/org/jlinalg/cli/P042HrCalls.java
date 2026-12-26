/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;

/** One P042 pair. Replay Figure_2/mutations_in_HR_pathway.R on the annotated study call tables. */
final class P042HrCalls {
    private P042HrCalls() {}
    record Event(String source, String chrom, int pos, String gene, String type) {}

    private static final List<String> ORDER = List.of("snv","ind","fsn","tsb","cnv","pm","delly","melt");
    private static final List<String> HEADER = List.of("#CHROM","POS","ID","REF","ALT","QUAL","FILTER","INFO");
    // The source's initial somatic panel includes both CHECK2 and CHEK2. The figure panel is narrower.
    private static final Set<String> SOMATIC = Set.of(
            "ARID1A","ATM","ATRX","BAP1","BARD1","BLM","BRCA1","BRCA2","BRIP1","CHEK1","CHECK2",
            "FANCA","FANCC","FANCD2","FANCE","FANCF","FANCG","FANCL","MRE11A","NBN","PALB2","RAD50",
            "RAD51","RAD51B","RAD51C","WRN","ABL1","ATR","CDKN1A","CDKN2A","CHEK2","FANCI","KDR",
            "MUTYH","POLE","POLQ","RAD51D","RAD54L","TP53");

    static List<Event> read(Map<String,Path> files, List<String> warnings) throws IOException {
        var result = new ArrayList<Event>();
        for (String key : ORDER) {
            Path path = files.get(key);
            if (path == null) throw new NoSuchFileException("Supply the annotated " + key + " VCF");
            new Calls(key, result).read(path, warnings);
        }
        return result;
    }

    private static final class Calls {
        private final String key;
        private final boolean germline;
        private final String source;
        private final List<Event> events;
        // R bind_rows appends all second breakpoints after all first breakpoints in the same file.
        private final List<Event> partners = new ArrayList<>();
        private int line;
        private long unterminated, incomplete, breakends, multiple, ignoredFilter, suffix;

        Calls(String key, List<Event> events) {
            this.key = key;
            this.events = events;
            germline = key.equals("pm") || key.equals("delly") || key.equals("melt");
            source = germline ? "germline" : "somatic";
        }

        void read(Path file, List<String> warnings) throws IOException {
            int columns = 0;
            try (var in = FollowupSupport.textReader(file)) {
                for (String s; (s = in.readLine()) != null;) {
                    line++;
                    if (s.isBlank() || s.startsWith("##")) continue;
                    String[] f = s.split("\t",-1);
                    if (columns == 0) {
                        if (f.length < 8 || !List.of(f).subList(0,8).equals(HEADER)
                                || (f.length > 8 && !f[8].equals("FORMAT"))
                                || new HashSet<>(List.of(f)).size() != f.length)
                            throw error("Use the standard VCF header from #CHROM to INFO, then optional FORMAT and samples");
                        columns = f.length;
                        continue;
                    }
                    if (f.length != columns || s.startsWith("#")) throw error("Check VCF field count and header");
                    if (!germline && !f[6].equals("PASS")) continue;
                    if (germline && !f[6].equals("PASS")) ignoredFilter++;
                    if (f[0].isBlank() || f[0].equals(".") || !f[0].equals(f[0].strip()))
                        throw error("Supply a chromosome");
                    int pos = position(f[1],"POS");
                    switch (key) {
                        case "snv","ind","pm","melt" -> mutation(f[0],pos,f[7]);
                        case "fsn","tsb","delly" -> structural(f[0],pos,f[7]);
                        case "cnv" -> copyNumber(f[0],pos,f[7]);
                        default -> throw error("Unknown call type");
                    }
                }
            }
            if (columns == 0) throw error("Missing VCF header");
            events.addAll(partners);
            String msg = "WARNING. P042 " + key + " VCF. ";
            if (unterminated > 0) warnings.add(msg + unterminated + " INFO values had no trailing semicolon. "
                    + "The authors' pattern treats them as absent. Check annotations before interpreting omissions.");
            if (suffix > 0) warnings.add(msg + suffix + " tags matched inside a longer INFO key or value. "
                    + "The source matches a suffix. Verify the annotation schema.");
            if (incomplete > 0) warnings.add(msg + incomplete + " missing annotations or symbols. "
                    + "Review omitted records and any incomplete evidence before using the gene counts.");
            if (breakends > 0) warnings.add(msg + breakends + " BND records. The study uses the first CHROM "
                    + "for both breakpoints, including POS2. Verify interchromosomal events before using LOH.");
            if (multiple > 0) warnings.add(msg + multiple + " comma-separated annotations. "
                    + "The source indexes pipe fields of the entire value without splitting transcripts.");
            if (ignoredFilter > 0) warnings.add(msg + ignoredFilter + " germline rows with FILTER other than PASS. "
                    + "The study does not test FILTER here. Confirm the upstream germline filtering.");
        }

        // Equivalent to the authors' (?<=KEY=)[^;]*(?=;) including the required final delimiter.
        private String tag(String info, String key) {
            int start = info.indexOf(key+"=");
            if (start < 0) return null;
            if (start > 0 && info.charAt(start-1) != ';') suffix++;
            start += key.length()+1;
            int end = info.indexOf(';',start);
            if (end < 0) {
                unterminated++;
                return null;
            }
            return info.substring(start,end);
        }

        private String[] annotation(String info, String name) {
            String value = tag(info,name);
            if (value == null) return new String[0];
            if (value.contains(",")) multiple++;
            return value.split("\\|",-1);
        }

        private boolean selected(String gene) {
            if (gene == null || gene.isEmpty()) {
                incomplete++;
                return false;
            }
            return germline || SOMATIC.contains(gene);
        }

        private void mutation(String chrom, int pos, String info) throws IOException {
            boolean melt = key.equals("melt");
            String[] csq = annotation(info,melt ? "CSQte" : "CSQ");
            if (!selected(csq.length >= 4 ? csq[3] : null)) return;
            String consequence = csq[1];
            if (consequence.contains("upstream_gene_variant") || (consequence.contains("intron_variant")
                    && (melt || !consequence.contains("splice_region_variant")))) return;
            if (key.equals("pm")) {
                String acmg = tag(info,"G_ACMG_class");
                String clinvar = csq.length >= 113 ? csq[112] : "";
                if (acmg == null || csq.length < 113) incomplete++;
                if (!((acmg != null && acmg.contains("pathogenic")) || csq[2].contains("HIGH")
                        || clinvar.contains("Pathogenic") || clinvar.contains("Likely_pathogenic"))) return;
            }
            events.add(new Event(source,chrom,pos,csq[3],melt ? type(info) : "PM"));
        }

        private String type(String info) throws IOException {
            String type = tag(info,"SVTYPE");
            if (type == null || type.isBlank() || type.equals("."))
                throw error("Provide SVTYPE with a trailing semicolon");
            return type;
        }

        private void structural(String chrom, int pos, String info) throws IOException {
            String[] a = annotation(info,"CSQ1"), b = annotation(info,"CSQ2");
            String first = a.length >= 2 ? a[1] : null, second = b.length >= 2 ? b[1] : null;
            boolean keepFirst = selected(first), keepSecond = selected(second);
            if (!keepFirst && !keepSecond) return;
            String type = type(info);
            if (type.equals("DUP") && !java.util.Objects.equals(first,second)) return;
            boolean bnd = type.equals("BND");
            if (bnd) breakends++;
            if (keepFirst) events.add(new Event(source,chrom,pos,first,type));
            if (keepSecond) {
                String end = bnd ? "POS2" : "END";
                partners.add(new Event(source,chrom,position(tag(info,end),end),second,type));
            }
        }

        private void copyNumber(String chrom, int pos, String info) {
            String gene = tag(info,"SYMBOL");
            if (!selected(gene)) return;
            String gvm = tag(info,"GVM");
            if (gvm == null) incomplete++;
            else if (!gvm.contains("AMP")) events.add(new Event(source,chrom,pos,gene,"BIDEL"));
        }

        private int position(String value, String name) throws IOException {
            if (value != null) {
                try {
                    int pos = Integer.parseInt(value);
                    if (pos > 0) return pos;
                } catch (NumberFormatException ignored) {}
            }
            throw error("Check positive integer " + name + " and semicolon-terminated INFO annotations");
        }

        private IOException error(String message) {
            return new IOException("P042 " + key + " VCF line " + line + ". " + message);
        }
    }
}
