/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.*;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.security.MessageDigest;
import java.security.NoSuchAlgorithmException;
import java.util.*;
import java.util.regex.*;
import java.util.zip.GZIPInputStream;

final class MetaBatOriginalFiles {
    private MetaBatOriginalFiles() {}
    record Contig(long length,String normalizedSha256) {}
    record BamInfo(Map<String,Integer> references,long records) {}
    private static final Pattern SUMMARY = Pattern.compile("^(\\d+) bins \\(([\\d.eE+-]+) bases in total\\) formed\\.$");
    private static final Pattern BIN_FILE = Pattern.compile("bin\\.([1-9]\\d*)\\.fa");
    private static final List<String> DEPTH_PREFIX = List.of("contigName","contigLen","totalAvgDepth");

    static Map<String,Contig> fasta(Path file) throws IOException {
        var result = new LinkedHashMap<String,Contig>();
        try (var raw = new BufferedInputStream(Files.newInputStream(file))) {
            raw.mark(2);
            boolean gz = raw.read()==0x1f && raw.read()==0x8b;
            raw.reset();
            try (var reader = new BufferedReader(new InputStreamReader(gz ? new GZIPInputStream(raw) : raw, StandardCharsets.UTF_8))) {
                String name = null;
                long length = 0;
                MessageDigest digest;
                try { digest = MessageDigest.getInstance("SHA-256"); }
                catch (NoSuchAlgorithmException e) { throw new AssertionError(e); }
                for (String line; (line=reader.readLine())!=null;) {
                    if (line.isEmpty()) continue;
                    if (line.charAt(0)=='>') {
                        if (name!=null) addContig(result,name,length,digest);
                        name = line.substring(1).strip().split("\\s+",2)[0];
                        if (name.isBlank()) throw new IOException("Empty FASTA sequence identifier in " + file);
                        length = 0;
                    } else {
                        if (name==null) throw new IOException("Expected a FASTA header in " + file);
                        for (int i=0;i<line.length();i++) {
                            char c=line.charAt(i);
                            if (c>127 || Character.isWhitespace(c)) throw new IOException("Malformed sequence text for " + name);
                            digest.update((byte)Character.toUpperCase(c));
                        }
                        length += line.length();
                    }
                }
                if (name!=null) addContig(result,name,length,digest);
            }
        }
        return result;
    }
    private static void addContig(Map<String,Contig> result,String name,long length,MessageDigest digest) throws IOException {
        if (length==0) throw new IOException("Empty FASTA sequence " + name);
        if (result.put(name,new Contig(length,HexFormat.of().formatHex(digest.digest())))!=null)
            throw new IOException("Duplicate FASTA sequence identifier " + name);
    }
    static List<Path> bamFiles(Path list) throws IOException {
        List<Path> files = new ArrayList<>();
        Set<String> labels = new HashSet<>();
        for (String line : Files.readAllLines(list)) {
            if (line.isBlank()) continue;
            Path bam = MetaBatOriginal.input(list.getParent().resolve(line),"BAM");
            if (!labels.add(bam.getFileName().toString())) throw new IOException("Duplicate BAM basename in sample roster: " + bam.getFileName());
            files.add(bam);
        }
        if (files.isEmpty()) throw new IOException("Supply one or more coordinate-sorted BAM paths in --bams");
        return files;
    }
    static BamInfo inspectBams(List<Path> files,Map<String,Contig> assembly,boolean checkReference) throws IOException {
        var factory = SamReaderFactory.makeDefault().validationStringency(ValidationStringency.SILENT)
                .enable(SamReaderFactory.Option.VALIDATE_CRC_CHECKSUMS);
        Map<String,Integer> refs = null;
        long records = 0;
        for (Path file : files) {
            try (SamReader sam = factory.open(file)) {
                if (sam.type()!=SamReader.Type.BAM_TYPE && sam.type()!=SamReader.Type.BAM_CSI_TYPE)
                    throw new IOException("Expected binary BAM alignment: " + file);
                var dict = new LinkedHashMap<String,Integer>();
                for (var sequence : sam.getFileHeader().getSequenceDictionary().getSequences())
                    if (dict.put(sequence.getSequenceName(),sequence.getSequenceLength())!=null) throw new IOException("Duplicate reference ID in BAM");
                if (dict.isEmpty()) throw new IOException("BAM lacks a reference dictionary: " + file);
                if (refs!=null && (!refs.equals(dict) || !new ArrayList<>(refs.keySet()).equals(new ArrayList<>(dict.keySet()))))
                    throw new IOException("BAM reference names, lengths or order disagree for " + file);
                refs = dict;
                try (var recordsInFile = sam.iterator()) {
                    while (recordsInFile.hasNext()) { recordsInFile.next(); records++; }
                }
            } catch (RuntimeException failure) {
                throw new IOException("Could not read complete BAM " + file + ": " + failure.getMessage(),failure);
            }
        }
        if (checkReference) {
            if (!new ArrayList<>(refs.keySet()).equals(new ArrayList<>(assembly.keySet()))) throw new IOException("FASTA and BAM reference identifiers or order disagree");
            for (var reference : refs.entrySet()) if (reference.getValue().longValue()!=assembly.get(reference.getKey()).length())
                throw new IOException("FASTA and BAM lengths disagree for " + reference.getKey());
        }
        return new BamInfo(refs,records);
    }

    private static double nonnegative(String text,String what) throws IOException {
        try {
            double x = Double.parseDouble(text);
            if (Double.isFinite(x) && x>=0) return x;
        } catch (NumberFormatException ignored) {}
        throw new IOException("Invalid " + what + ": " + text);
    }
    private static long integer(String text,String what) throws IOException {
        try { return Long.parseLong(text); }
        catch (NumberFormatException e) { throw new IOException("Invalid " + what + ": " + text,e); }
    }
    private static boolean undefinedVariance(String value) {
        return value.equalsIgnoreCase("-nan") || value.equalsIgnoreCase("nan") || value.equalsIgnoreCase("+nan");
    }
    static void validateInputDepth(Path file,Map<String,Contig> assembly,List<String> warnings) throws IOException {
        Set<String> seen = new HashSet<>();
        int common = 0;
        long undefined = 0;
        try (var reader = Files.newBufferedReader(file)) {
            String header = reader.readLine();
            List<String> h = header==null ? List.of() : Arrays.asList(header.split("\t",-1));
            if (h.size()<5 || !h.subList(0,3).equals(DEPTH_PREFIX) || (h.size()-3)%2!=0)
                throw new IOException("Provide a standard uncompressed JGI abundance table with contigName, contigLen, totalAvgDepth and paired sample mean/variance columns");
            for (int i=3;i<h.size();i+=2) if (!h.get(i+1).equals(h.get(i)+"-var"))
                throw new IOException("A JGI variance column must follow each sample mean");
            for (String line; (line=reader.readLine())!=null;) {
                String[] row = line.split("\t",-1);
                if (row.length!=h.size()) throw new IOException("Ragged JGI depth row");
                String label = row[0].split("\\s+",2)[0];
                if (label.isEmpty() || !seen.add(label)) throw new IOException("Blank or duplicate JGI contig identifier " + label);
                long len = integer(row[1],"contig length");
                for (int j=2;j<row.length;j++) {
                    if (j>=4 && j%2==0 && undefinedVariance(row[j])) undefined++;
                    else nonnegative(row[j],"JGI depth or variance");
                }
                if (assembly.containsKey(label)) {
                    if (assembly.get(label).length()!=len) throw new IOException("Depth table and FASTA lengths disagree for " + label);
                    common++;
                }
            }
        }
        if (undefined>0) warnings.add("Input depth table retains " + undefined + " undefined original JGI sample variance values.");
        if (common==0) throw new IOException("The depth table and assembly have no shared contigs");
        if (common<assembly.size() || common<seen.size()) warnings.add("The original abundance/assembly overlap contains " + common +
                " contigs of " + assembly.size() + " assembly records and " + seen.size() + " depth rows.");
    }
    static Map<String,Object> verifyDepth(Path file,Path log,List<Path> bams,BamInfo info,boolean variance,int minLength,List<String> warnings) throws IOException {
        boolean finished=false;
        try (var lines=Files.lines(log)) { finished=lines.anyMatch(s -> s.strip().equals("Finished")); }
        if (!finished || !Files.isRegularFile(file)) throw new IOException("Original JGI did not write a complete depth table and completion marker");
        List<String> header = new ArrayList<>(DEPTH_PREFIX);
        for (Path bam : bams) {
            String name=bam.getFileName().toString();
            header.add(name);
            if (variance) header.add(name+"-var");
        }
        int count=0;
        boolean any=false;
        long undefined=0;
        try (var reader=Files.newBufferedReader(file)) {
            if (!String.join("\t",header).equals(reader.readLine())) throw new IOException("Original JGI output sample names, variance columns or order differ from requested BAMs");
            for (var ref : info.references().entrySet()) {
                if (ref.getValue()<minLength) continue;
                String line=reader.readLine();
                String[] row=line==null ? new String[0] : line.split("\t",-1);
                if (row.length!=header.size() || !ref.getKey().equals(row[0]) || integer(row[1],"contig length")!=ref.getValue())
                    throw new IOException("Missing, reordered or inconsistent JGI result for " + ref.getKey());
                any |= nonnegative(row[2],"total average depth")>0;
                for (int j=3;j<row.length;j++) {
                    if (variance && j%2==0 && undefinedVariance(row[j])) undefined++;
                    else nonnegative(row[j],"sample mean or variance");
                }
                count++;
            }
            if (reader.readLine()!=null) throw new IOException("Unexpected extra JGI contig");
        }
        if (undefined>0) warnings.add("JGI emitted " + undefined + " undefined sample variance values (for example, one effective base). Original NaN tokens are preserved.");
        if (!any) warnings.add("JGI reported no positive total average depth. Check coverage, read identity, mapping quality and contig filters.");
        if (!variance) warnings.add("JGI omitted variance as requested. bin-original requires the standard mean/variance table.");
        return Map.of("bam_count",bams.size(),"bam_records_read",info.records(),"reference_contigs",info.references().size(),
                "reported_contigs",count,"variance_columns",variance,"undefined_variance_values",undefined,"any_positive_depth",any);
    }

    static Map<String,Object> verifyBins(Path dir,Path log,Map<String,Contig> assembly,boolean noDepth,boolean unbinned,Path work,List<String> warnings) throws IOException {
        long n=-1, reportedBases=-1;
        try (var reader=Files.newBufferedReader(log)) {
            for (String line;(line=reader.readLine())!=null;) {
                if (line.contains("[Warning!]") && warnings.size()<20) warnings.add(line.strip());
                var match=SUMMARY.matcher(line.strip());
                if (match.matches()) {
                    n=integer(match.group(1),"bin count");
                    try { reportedBases=new java.math.BigDecimal(match.group(2)).longValueExact(); }
                    catch (ArithmeticException | NumberFormatException e) { throw new IOException("Invalid original base count",e); }
                }
            }
        }
        if (n<0) throw new IOException("Original MetaBAT2 exited without its terminal bin and base count");
        Path memberships=dir.resolve("bin");
        boolean saved=Files.isRegularFile(memberships, LinkOption.NOFOLLOW_LINKS);
        if (n>0 && !saved) throw new IOException("Original did not write requested cluster memberships");
        var clusters=new LinkedHashMap<String,Long>();
        if (saved) try (var reader=Files.newBufferedReader(memberships)) {
            for (String line;(line=reader.readLine())!=null;) {
                String[] row=line.split("\t",-1);
                if (row.length!=2 || !assembly.containsKey(row[0])) throw new IOException("Unknown contig or malformed original membership");
                long id=integer(row[1],"internal cluster");
                if (id<0 || clusters.put(row[0],id)!=null) throw new IOException("Invalid or duplicate original membership");
            }
        }
        if (saved && noDepth) {
            long included=assembly.values().stream().filter(c -> c.length()>=1000).count();
            if (clusters.size()!=included) throw new IOException("Incomplete composition-only membership roster");
        }
        var bins=new TreeMap<Long,Path>();
        try (var files=Files.newDirectoryStream(dir)) {
            for (Path f : files) {
                String name=f.getFileName().toString();
                if (!Files.isRegularFile(f,LinkOption.NOFOLLOW_LINKS)) throw new IOException("Unexpected original output " + name);
                if (name.equals("bin") || unbinned && name.equals("bin.unbinned.fa")) continue;
                var m=BIN_FILE.matcher(name);
                if (!m.matches()) throw new IOException("Unexpected original output " + name);
                bins.put(integer(m.group(1),"bin number"),f);
            }
        }
        if (bins.size()!=n) throw new IOException("Original reported " + n + " bins but wrote " + bins.size() + " FASTAs");
        Map<String,Long> emitted=new HashMap<>();
        Set<Long> emittedGroups=new HashSet<>();
        long bases=0,seq=0;
        try (var members=Files.newBufferedWriter(work.resolve("bin-contigs.tsv"));var summary=Files.newBufferedWriter(work.resolve("bin-summary.tsv"))) {
            members.write("contig\toutput_bin\toriginal_internal_cluster\tlength\n");
            summary.write("output_bin\toriginal_internal_cluster\tcontigs\tbases\n");
            for (var bin : bins.entrySet()) {
                if (bin.getKey()!=++seq) throw new IOException("Nonsequential original bin filenames");
                var records=fasta(bin.getValue());
                long size=0, group=-1;
                for (var entry : records.entrySet()) {
                    String id=entry.getKey();
                    Long internal=clusters.get(id);
                    if (!entry.getValue().equals(assembly.get(id)) || internal==null || internal==0 || emitted.put(id,bin.getKey())!=null)
                        throw new IOException("Changed, repeated or missing original contig in output bin: " + id);
                    if (group!=-1 && internal!=group) throw new IOException("Bin contains conflicting source internal labels");
                    group=internal;
                    size+=entry.getValue().length();
                    FollowupSupport.row(members,new String[]{id,bin.getKey().toString(),internal.toString(),Long.toString(entry.getValue().length())});
                }
                if (records.isEmpty() || !emittedGroups.add(group)) throw new IOException("Empty or multiply emitted source cluster");
                summary.write(bin.getKey()+"\t"+group+"\t"+records.size()+"\t"+size+"\n");
                bases+=size;
            }
        }
        if (bases!=reportedBases) throw new IOException("Original base count disagrees with the emitted FASTA sequences");
        for (var entry:clusters.entrySet()) if (emittedGroups.contains(entry.getValue()) && !emitted.containsKey(entry.getKey()))
            throw new IOException("A member of an emitted cluster is absent: "+entry.getKey());
        if (saved && unbinned) {
            Path remaining=dir.resolve("bin.unbinned.fa");
            if (!Files.isRegularFile(remaining)) throw new IOException("Original unbinned FASTA missing");
            var records=fasta(remaining);
            for (var r:records.entrySet()) if (!r.getValue().equals(assembly.get(r.getKey())) || !Long.valueOf(0).equals(clusters.get(r.getKey())))
                throw new IOException("Unexpected unassigned contig " + r.getKey());
            if (records.size()!=clusters.values().stream().filter(id->id==0).count()) throw new IOException("Incomplete unbinned FASTA");
        }
        if (n==0) warnings.add(saved ? "Original MetaBAT2 reported zero bins meeting the requested settings." :
                "Original MetaBAT2 reported zero bins and returned before writing any cluster membership or unbinned FASTA.");
        return Map.of("assembly_contigs",assembly.size(),"formed_bins",n,"emitted_contigs",emitted.size(),"emitted_bases",bases,
                "original_membership_written",saved,"original_membership_rows",clusters.size(),"composition_only",noDepth);
    }
}
