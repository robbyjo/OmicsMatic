/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.tribble.readers.TabixReader;
import htsjdk.tribble.index.tabix.TabixFormat;
import htsjdk.tribble.index.tabix.TabixIndex;
import htsjdk.tribble.util.LittleEndianInputStream;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPInputStream;
import static org.jlinalg.cli.BayesDelInputs.*;

final class Vest4Table {
    static final String NA="NA";
    record Effect(String transcript,String protein,String aaRef,String aaPos,String aaAlt) {}
    record Slot(Effect effect,String hgvs,String score) {}
    record SourceRow(String rank,List<Slot> slots) {}
    static final class Site {
        final List<SourceRow> records=new ArrayList<>();
        boolean positionPresent,refPresent;
    }
    private record Columns(int chrom,int pos,int ref,int alt,int transcript,int protein,int aaRef,int aaPos,
                           int aaAlt,int hgvs,int score,int rank) {
        Columns(String[] h,boolean old) throws IOException {
            this(old?requireColumn(h,"hg19_chr"):requireColumn(h,"chr","chrom"),
                 old?requireColumn(h,"hg19_pos(1-based)","hg19_pos"):requireColumn(h,"pos(1-based)","pos"),
                 requireColumn(h,"ref"),requireColumn(h,"alt"),requireColumn(h,"Ensembl_transcriptid"),
                 column(h,"Ensembl_proteinid"),column(h,"aaref"),column(h,"aapos"),column(h,"aaalt"),
                 column(h,"HGVSp_VEP"),requireColumn(h,"VEST4_score"),column(h,"VEST4_rankscore"));
        }
    }
    private Vest4Table() {}

    static String field(String[] row,int index) throws IOException {
        if (index<0) return NA;
        if (index>=row.length) throw new IOException("Short table row at column "+(index+1));
        return clean(row[index]);
    }
    private static String clean(String value) {
        String s=value.trim();
        return s.isEmpty() || s.equals(".") || s.equals("NA") ? NA : s;
    }
    private static String probability(String value,String column) throws IOException {
        if (value.equals(NA)) return NA;
        try {
            double d=Double.parseDouble(value);
            if (Double.isFinite(d) && d>=0 && d<=1) return value;
        } catch (NumberFormatException ignored) { }
        throw new IOException("Invalid "+column+" value '"+value+"'. Expected a finite value from 0 to 1 or a missing field");
    }
    private static String[] vector(String[] fields,int index,int size,String name) throws IOException {
        String raw=field(fields,index);
        if (raw.equals(NA)) {
            String[] missing=new String[size];
            Arrays.fill(missing,NA);
            return missing;
        }
        String[] result=raw.split(";",-1);
        if (result.length!=size) throw new IOException(name+" has "+result.length+" entries for "+size+
                " Ensembl transcripts. Restore the original positional dbNSFP vectors");
        return result;
    }
    private static SourceRow data(String[] f,Columns c) throws IOException {
        String[] tx=field(f,c.transcript()).split(";",-1);
        String[] protein=vector(f,c.protein(),tx.length,"Ensembl_proteinid");
        String[] positions=vector(f,c.aaPos(),tx.length,"aapos");
        String[] scores=vector(f,c.score(),tx.length,"VEST4_score");
        String[] hgvs=vector(f,c.hgvs(),tx.length,"HGVSp_VEP");
        String aaRef=field(f,c.aaRef()),aaAlt=field(f,c.aaAlt());
        List<Slot> slots=new ArrayList<>(tx.length);
        for (int i=0;i<tx.length;i++) {
            Effect effect=new Effect(clean(tx[i]),clean(protein[i]),aaRef,clean(positions[i]),aaAlt);
            slots.add(new Slot(effect,clean(hgvs[i]),probability(clean(scores[i]),"VEST4_score")));
        }
        return new SourceRow(probability(field(f,c.rank()),"VEST4_rankscore"),slots);
    }
    private static BufferedReader open(Path path) throws IOException {
        String name=path.toString();
        if (!(name.endsWith(".bgz") || name.endsWith(".bgzf"))) return FollowupSupport.textReader(path);
        InputStream raw=Files.newInputStream(path);
        try {return new BufferedReader(new InputStreamReader(new GZIPInputStream(raw),StandardCharsets.UTF_8));}
        catch (IOException ex) {raw.close();throw ex;}
    }
    static Map<Key,Site> lookup(String spec,String build,Map<Key,Hit> hits,Map<String,String> hashes,List<String> warnings) throws IOException {
        boolean old=build.equals("GRCh37");
        if (old && spec.contains("{chrom}")) throw new IOException("Supply a specific dbNSFP file or a combined table for GRCh37 secondary coordinates");
        Map<Key,Site> output=new LinkedHashMap<>();
        Map<Path,Map<String,Map<Integer,List<Key>>>> files=new LinkedHashMap<>();
        if (!spec.contains("{chrom}")) files.put(Path.of(spec),new HashMap<>());
        for (var e:hits.entrySet()) {
            Key k=e.getKey();
            output.put(k,new Site());
            if (e.getValue().reason!=null) continue;
            if (spec.contains("{chrom}") && (!k.chr().matches("[a-zA-Z0-9_.-]+") || k.chr().contains("..")))
                throw new IOException("Invalid chromosome for a filename template: "+k.chr());
            Path file=Path.of(spec.replace("{chrom}",k.chr()));
            files.computeIfAbsent(file,i->new HashMap<>()).computeIfAbsent(k.chr(),i->new TreeMap<>())
                    .computeIfAbsent(k.pos(),i->new ArrayList<>()).add(k);
        }
        long[] slots={0};
        for (var entry:files.entrySet()) {
            Path file=entry.getKey();
            if (!Files.isRegularFile(file)) throw new NoSuchFileException(file.toString());
            hashes.put(file.toString(),FollowupSupport.hash(file));
            try (var reader=open(file)) {
                String line;
                do {line=reader.readLine();} while (line!=null && (line.startsWith("##") || line.isBlank()));
                if (line==null) throw new IOException("Empty dbNSFP table: "+file);
                Columns c=new Columns(line.split("\t",-1),old);
                Path index=Path.of(file+".tbi");
                boolean useIndex=false;
                if (!old && Files.isRegularFile(index)) {
                    hashes.put(index.toString(),FollowupSupport.hash(index));
                    useIndex=matchesAxis(index,c);
                    if (!useIndex) warnings.add("The tabix index for "+file+" uses another column or coordinate convention. Read the full table on its GRCh38 columns. For indexed lookup rebuild the tabix index on the one-based primary chromosome and position columns.");
                }
                if (useIndex) {
                    indexed(file,index,c,entry.getValue(),output,slots);
                } else {
                    while ((line=reader.readLine())!=null) {
                        if (!line.isBlank() && !line.startsWith("#")) consume(line,c,entry.getValue(),output,slots);
                    }
                }
            }
        }
        return output;
    }
    private static boolean matchesAxis(Path index,Columns c) throws IOException {
        // Read only the TBI header. The query reader loads its full bin index separately.
        try (var data=new LittleEndianInputStream(new GZIPInputStream(Files.newInputStream(index)))) {
            if (data.readInt()!=TabixIndex.MAGIC_NUMBER) throw new IOException("Invalid tabix index: "+index);
            data.readInt(); // number of reference sequences
            int flags=data.readInt();
            int sequenceColumn=data.readInt();
            int startColumn=data.readInt();
            int endColumn=data.readInt();
            return flags==TabixFormat.GENERIC_FLAGS && sequenceColumn==c.chrom()+1
                    && startColumn==c.pos()+1 && (endColumn==0 || endColumn==startColumn);
        }
    }
    private static void indexed(Path file,Path index,Columns c,Map<String,Map<Integer,List<Key>>> query,
                                Map<Key,Site> output,long[] slots) throws IOException {
        try (var tabix=new TabixReader(file.toString(),index.toString())) {
            Map<String,String> names=new HashMap<>();
            for (String contig:tabix.getChromosomes()) {
                if (names.put(chromosome(contig),contig)!=null) throw new IOException("Ambiguous chromosome aliases in "+index);
            }
            for (var group:query.entrySet()) {
                String contig=names.get(group.getKey());
                if (contig==null) continue;
                for (int position:group.getValue().keySet()) {
                    var rows=tabix.query(contig,position-1,position);
                    if (rows==null) continue;
                    String line;
                    while ((line=rows.next())!=null) consume(line,c,query,output,slots);
                }
            }
        }
    }
    private static void consume(String line,Columns c,Map<String,Map<Integer,List<Key>>> query,
                                Map<Key,Site> output,long[] slots) throws IOException {
        String[] fields=line.split("\t",-1);
        String chr=field(fields,c.chrom()),pos=field(fields,c.pos());
        if (chr.equals(NA) || pos.equals(NA)) return;
        var positions=query.get(chromosome(chr));
        if (positions==null) return;
        var keys=positions.get(position(pos));
        if (keys==null) return;
        String ref=field(fields,c.ref()),alt=field(fields,c.alt());
        for (Key key:keys) {
            Site site=output.get(key);
            site.positionPresent=true;
            if (!key.ref().equalsIgnoreCase(ref)) continue;
            site.refPresent=true;
            if (!key.alt().equalsIgnoreCase(alt)) continue;
            SourceRow record=data(fields,c);
            slots[0]+=record.slots().size();
            if (slots[0]>Runtime.getRuntime().maxMemory()/1600L)
                throw new IOException("Matched transcript records exceed available Java heap. Split the query by chromosome or increase the heap");
            site.records.add(record);
        }
    }
}
