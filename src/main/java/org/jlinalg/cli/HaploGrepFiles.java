/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPInputStream;

/** Validate human mitochondrial input identities and the unmodified version-specific report. */
final class HaploGrepFiles {
    private HaploGrepFiles() {}
    record Input(Set<String> samples, long records, boolean gzip) {}
    record Report(long rows, int samples, int shortRankings, int nonfiniteQualities) {}

    static Input stage(Path source, Path target, String format, String mtContig) throws IOException {
        boolean compressed;
        try (BufferedInputStream raw = new BufferedInputStream(Files.newInputStream(source))) {
            raw.mark(2);
            compressed = raw.read() == 0x1f && raw.read() == 0x8b;
            raw.reset();
            try (InputStream plain = compressed ? new GZIPInputStream(raw) : raw) {
                Files.copy(plain,target);
            }
        }
        Set<String> ids = new LinkedHashSet<>();
        try (BufferedReader in = Files.newBufferedReader(target)) {
            long rows = switch(format) {
                case "hsd" -> hsd(in,ids);
                case "vcf" -> vcf(in,ids,mtContig);
                case "fasta" -> fasta(in,ids);
                default -> throw new IOException("Specify hsd, fasta or vcf");
            };
            if (ids.isEmpty() || rows == 0) throw new IOException("No human mitochondrial samples or records in " + format + " input");
            return new Input(Collections.unmodifiableSet(ids),rows,compressed);
        }
    }

    private static void sample(Set<String> ids, String id) throws IOException {
        // TestSample replaces literal pipes and spaces in IDs after trimming.
        String normalized = id.trim().replace('|','_').replace(' ','_');
        if (normalized.isBlank() || normalized.chars().anyMatch(Character::isISOControl))
            throw new IOException("Missing or invalid sample identifier");
        if (!ids.add(normalized))
            throw new IOException("Sample identifiers collide after HaploGrep's name normalization: " + normalized);
    }

    private static long hsd(BufferedReader in, Set<String> ids) throws IOException {
        boolean first = true;
        for (String line; (line=in.readLine())!=null;) {
            if (line.isBlank()) continue;
            String[] fields=line.split("\t",-1);
            if (first && line.toLowerCase(Locale.ROOT).contains("range")) {
                // The importer treats its first line containing 'range' as a header.
                if (fields.length >= 2 && fields[1].strip().matches("[0-9].*"))
                    throw new IOException("The original HSD importer would skip the first sample because its line contains 'range'. Add an explicit ID/Range/Haplogroup/Polymorphisms header");
                first=false;
                continue;
            }
            first=false;
            if (fields.length<3 || fields[1].isBlank())
                throw new IOException("HSD rows require a tab-delimited sample ID, covered range and haplogroup/variant fields");
            sample(ids,fields[0]);
        }
        return ids.size();
    }

    private static long fasta(BufferedReader in, Set<String> ids) throws IOException {
        boolean sequence=false;
        for(String line;(line=in.readLine())!=null;) {
            if (line.isBlank()) continue;
            if (line.startsWith(">")) {
                if (!ids.isEmpty() && !sequence) throw new IOException("FASTA record contains no sequence");
                String description=line.substring(1).strip();
                sample(ids,description.split("\\s+",2)[0]);
                sequence=false;
            } else {
                if (ids.isEmpty()) throw new IOException("FASTA input requires a >sample header before sequence data");
                String nucleotides=line.strip();
                if (!nucleotides.matches("(?i)[ACGTRYSWKMBDHVN.-]+"))
                    throw new IOException("Unexpected character in the mitochondrial FASTA sequence");
                sequence=true;
            }
        }
        if (!ids.isEmpty() && !sequence) throw new IOException("FASTA record contains no sequence");
        return ids.size();
    }

    private static final Set<String> MITO_CONTIGS=Set.of("M","MT","CHRM","CHRMT","RCRS","RSRS",
            "NC_012920","NC_012920.1","J01415","J01415.2");
    private static long vcf(BufferedReader in, Set<String> ids, String mtContig) throws IOException {
        String contig=null;
        long rows=0;
        int columns=0;
        for(String line;(line=in.readLine())!=null;) {
            if (line.isBlank() || line.startsWith("##")) continue;
            String[] fields=line.split("\t",-1);
            if (line.startsWith("#CHROM\t")) {
                if(columns>0 || fields.length<10 || !fields[8].equals("FORMAT"))
                    throw new IOException("VCF requires one #CHROM header and at least one named genotype sample");
                for(int i=9;i<fields.length;i++) sample(ids,fields[i]);
                columns=fields.length;
                continue;
            }
            if(columns==0 || fields.length!=columns) throw new IOException("VCF records and sample header have inconsistent columns");
            String chromosome=fields[0];
            if (mtContig==null ? !MITO_CONTIGS.contains(chromosome.toUpperCase(Locale.ROOT)) : !chromosome.equals(mtContig))
                throw new IOException("VCF input must contain only human mitochondrial variants. For a custom mitochondrial contig use --mt-contig NAME; first unexpected contig was "+chromosome);
            if(contig!=null && !chromosome.equals(contig)) throw new IOException("Multiple VCF contigs. Supply a single human mitochondrial coordinate system");
            contig=chromosome;
            int pos;
            try { pos=Integer.parseInt(fields[1]); }
            catch(NumberFormatException e) {throw new IOException("Invalid mitochondrial VCF position: "+fields[1]);}
            if (pos<1 || pos>16569) throw new IOException("Mitochondrial VCF position outside 1–16569: "+pos);
            rows++;
        }
        return rows;
    }

    private static List<String> quotedTsv(String line) throws IOException {
        var fields=new ArrayList<String>();
        for(String field:line.split("\t",-1)) {
            if(field.startsWith("\"")) {
                if(field.length()<2 || !field.endsWith("\"")) throw new IOException("Malformed quoted field in original report");
                field=field.substring(1,field.length()-1).replace("\"\"","\"");
            }
            fields.add(field);
        }
        return fields;
    }

    static Report verify(Path path, Input input, int hits, boolean extended, boolean singleHit) throws IOException {
        if(!Files.isRegularFile(path, LinkOption.NOFOLLOW_LINKS) || Files.size(path)==0)
            throw new IOException("HaploGrep did not produce a classification report");
        Map<String,Set<Integer>> observed=new HashMap<>();
        long rows=0;
        int nonfinite=0;
        try(var in=Files.newBufferedReader(path)) {
            String header=in.readLine();
            if(header==null) throw new IOException("Empty classification report");
            var fields=quotedTsv(header);
            String scoreField=singleHit?"Overall_Rank":"Quality";
            if(!fields.containsAll(List.of("SampleID","Haplogroup","Range",scoreField)) || !singleHit && !fields.contains("Rank") ||
                    extended && !fields.containsAll(List.of("Not_Found_Polys","Found_Polys","Remaining_Polys","AAC_In_Remainings","Input_Sample")))
                throw new IOException("Unexpected HaploGrep report header: "+header);
            int id=fields.indexOf("SampleID"),rank=fields.indexOf("Rank"),hg=fields.indexOf("Haplogroup"),q=fields.indexOf(scoreField);
            for(String line;(line=in.readLine())!=null;) {
                if(line.isBlank()) continue;
                var values=quotedTsv(line);
                if(values.size()!=fields.size()) throw new IOException("Malformed HaploGrep report row");
                String sample=values.get(id);
                if(!input.samples().contains(sample)) throw new IOException("Unexpected output sample: "+sample);
                int ordinal;
                double quality;
                try {
                    ordinal=singleHit?1:Integer.parseInt(values.get(rank));
                    quality=Double.parseDouble(values.get(q));
                } catch(NumberFormatException bad) { throw new IOException("Malformed original rank or quality for "+sample); }
                if(!Double.isFinite(quality)) nonfinite++;
                if(ordinal<1 || ordinal>hits || values.get(hg).isBlank() || !observed.computeIfAbsent(sample,k->new HashSet<>()).add(ordinal))
                    throw new IOException("Missing haplogroup or invalid/duplicate rank for "+sample);
                rows++;
            }
        }
        if(!observed.keySet().equals(input.samples())) throw new IOException("Incomplete original classifications: "+observed.size()+" of "+input.samples().size()+" supplied samples");
        int shortRankings=0;
        for(var entry:observed.entrySet()) {
            var ranks=entry.getValue();
            if(!ranks.contains(1) || Collections.max(ranks)!=ranks.size()) throw new IOException("Incomplete original ranked series for "+entry.getKey());
            if(ranks.size()<hits) shortRankings++;
        }
        return new Report(rows,observed.size(),shortRankings,nonfinite);
    }
}
