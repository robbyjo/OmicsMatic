/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.sequence;

import htsjdk.samtools.util.SortingCollection;
import java.io.*;
import java.math.BigDecimal;
import java.nio.ByteBuffer;
import java.nio.charset.CodingErrorAction;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.nio.file.attribute.BasicFileAttributes;
import java.security.*;
import java.util.*;

/** Complete original STARsolo plain-MEX audits. Source files and stored zeros are never rewritten. */
public final class StarSoloCounts {
    private StarSoloCounts() { }
    public record Limits(long fileBytes,int lineBytes,int axisEntries,long storedEntries,
                         int numericCharacters,int numericScale,int sortMemoryRecords,long scratchBytes,int scratchFiles) {
        public Limits {
            if(fileBytes<1||lineBytes<1||lineBytes>16777216||axisEntries<1||storedEntries<0||numericCharacters<1
                    ||numericCharacters>1048576||numericScale<0||numericScale>1048576||sortMemoryRecords<1
                    ||sortMemoryRecords>10000000||scratchBytes<1||scratchFiles<1)
                throw new IllegalArgumentException("Positive complete matrix and sort capacities required");
        }
    }
    public record Pin(long bytes,String sha256) { }
    public record Table(Pin file,List<String> originalRows,List<List<String>> fields) {
        public Table {originalRows=List.copyOf(originalRows);fields=fields.stream().map(List::copyOf).toList();}
    }
    public record Matrix(Pin file,int rows,int columns,long storedEntries,long explicitZeroEntries,
                         long nonzeroEntries,String total,List<String> rowTotals,List<String> columnTotals,
                         String completeNumericalSha256) {
        public Matrix {rowTotals=List.copyOf(rowTotals);columnTotals=List.copyOf(columnTotals);}
    }
    public record Pair(Matrix raw,Matrix filtered,boolean allFilteredValuesEqualRaw) { }
    public record Audit(Table features,Table barcodes,Table filteredFeatures,Table filteredBarcodes,
                        Map<String,Pair> matrices,boolean originalFilesUnchanged,boolean temporarySortsRemoved) {
        public Audit {matrices=Collections.unmodifiableMap(new TreeMap<>(matrices));}
    }

    /** Inspect every plain .mtx file and optional filtered counterpart, including empty axes and stored zeros. */
    public static Audit inspect(Path rawDirectory,Path filteredDirectory,Path newScratch,Limits limits,Runnable cancellation)throws IOException {
        Objects.requireNonNull(limits);Objects.requireNonNull(cancellation);
        Path raw=canonicalDirectory(rawDirectory),filtered=filteredDirectory==null?null:canonicalDirectory(filteredDirectory);
        Path scratch=newScratch.toAbsolutePath().normalize();canonicalDirectory(scratch.getParent());
        if(scratch.startsWith(raw)||raw.startsWith(scratch)||filtered!=null&&(scratch.startsWith(filtered)||filtered.startsWith(scratch)||raw.equals(filtered)))
            throw new IOException("Require disjoint source raw/filtered directories and NEW count-audit scratch");
        Files.createDirectory(scratch);var identities=new LinkedHashMap<Path,State>();
        try {
            Table features=table(raw.resolve("features.tsv"),false,limits,cancellation,identities);
            Table barcodes=table(raw.resolve("barcodes.tsv"),true,limits,cancellation,identities);
            capacityAxes(features,barcodes,limits);
            Table ff=null,fb=null;int[] map=null;boolean[] selected=null;
            if(filtered!=null){
                ff=table(filtered.resolve("features.tsv"),false,limits,cancellation,identities);
                fb=table(filtered.resolve("barcodes.tsv"),true,limits,cancellation,identities);capacityAxes(ff,fb,limits);
                if(!ff.originalRows.equals(features.originalRows))throw new IOException("Filtered feature rows/order differ from the complete original raw features");
                var columns=new HashMap<String,Integer>();for(int i=0;i<barcodes.originalRows.size();i++)columns.put(barcodes.originalRows.get(i),i);
                map=new int[fb.originalRows.size()];selected=new boolean[barcodes.originalRows.size()];
                for(int i=0;i<map.length;i++){
                    Integer source=columns.get(fb.originalRows.get(i));if(source==null)throw new IOException("Filtered barcode is absent from raw source; no identifier aliases inferred");
                    map[i]=source;selected[source]=true;
                }
            }
            var rawMatrices=matrices(raw);var filteredMatrices=filtered==null?Map.<String,Path>of():matrices(filtered);
            var requiredFiltered=new TreeSet<String>();for(String name:rawMatrices.keySet())if(!name.startsWith("UniqueAndMult-"))requiredFiltered.add(name);
            if(rawMatrices.isEmpty()||filtered!=null&&!requiredFiltered.equals(filteredMatrices.keySet()))throw new IOException("Missing/extra complete filtered source matrices; original UniqueAndMult supplemental matrices are raw-only");
            var reports=new TreeMap<String,Pair>();int index=0;
            for(var item:rawMatrices.entrySet()){
                cancellation.run();Scan a=scan(item.getValue(),features,barcodes,null,scratch.resolve("raw-"+index),limits,cancellation,identities);
                Scan b=null;boolean equal=false;
                if(filteredMatrices.containsKey(item.getKey())){
                    b=scan(filteredMatrices.get(item.getKey()),ff,fb,map,scratch.resolve("filtered-"+index),limits,cancellation,identities);
                    compare(a,b,selected);equal=true;
                }
                reports.put(item.getKey(),new Pair(a.report,b==null?null:b.report,equal));
                a.cleanup();if(b!=null)b.cleanup();index++;
            }
            for(var item:identities.entrySet())item.getValue().verify(item.getKey());
            try(var entries=Files.list(scratch)){if(entries.findAny().isPresent())throw new IOException("Count-audit sort scratch retains an unexpected member");}
            Files.delete(scratch);
            return new Audit(features,barcodes,ff,fb,reports,true,true);
        }catch(IOException failure){throw failure;}
        catch(RuntimeException failure){throw new IOException("Complete STARsolo count audit failed; retain original source files and failed scratch",failure);}
    }

    private static void capacityAxes(Table features,Table barcodes,Limits limits)throws IOException {
        if((long)features.originalRows.size()+barcodes.originalRows.size()>limits.axisEntries)throw new IOException("Complete feature/barcode population exceeds declared native axis capacity");
    }
    private static Path canonicalDirectory(Path path)throws IOException {
        if(path==null)throw new IOException("Explicit canonical count directory required");
        Path p=path.toAbsolutePath().normalize();if(!Files.isDirectory(p,LinkOption.NOFOLLOW_LINKS)||!p.toRealPath().equals(p))throw new IOException("Require an unlinked canonical count directory: "+p);return p;
    }
    private static Map<String,Path> matrices(Path dir)throws IOException {
        var result=new TreeMap<String,Path>();try(var stream=Files.list(dir)){
            for(Path p:stream.toList())if(p.getFileName().toString().endsWith(".mtx")){
                if(!Files.isRegularFile(p,LinkOption.NOFOLLOW_LINKS)||!p.toRealPath().equals(p))throw new IOException("Linked/nonregular source matrix");
                result.put(p.getFileName().toString(),p);
            }
        }return result;
    }
    private static Table table(Path path,boolean barcode,Limits limits,Runnable cancellation,Map<Path,State> states)throws IOException {
        var rows=new ArrayList<String>();var fields=new ArrayList<List<String>>();var seen=new HashSet<String>();Pin identity;
        try(var input=new Lines(path,limits,cancellation)){
            String line;while((line=input.line())!=null){
                if(rows.size()>=limits.axisEntries)throw new IOException("Complete original axis table exceeds declared capacity");
                if(line.isEmpty()||line.indexOf('\0')>=0)throw new IOException("Empty/NUL original source axis row; retain it without identifier repair");
                var values=List.of(line.split("\t",-1));
                if(barcode&&(values.size()!=1||!seen.add(line)))throw new IOException("Repeated or multicolumn raw/filtered barcode; no silent merging or identifier changes");
                rows.add(line);fields.add(values);
            }identity=input.finished();states.put(path,input.state);
        }return new Table(identity,rows,fields);
    }

    private record Entry(int column,int row,String value) { }
    private static final Comparator<Entry> ORDER=Comparator.comparingInt(Entry::column).thenComparingInt(Entry::row);
    private static final class Scan {
        final Matrix report;final SortingCollection<Entry> entries;final Path temporary;
        Scan(Matrix report,SortingCollection<Entry> entries,Path temporary){this.report=report;this.entries=entries;this.temporary=temporary;}
        void cleanup()throws IOException {entries.cleanup();try(var files=Files.list(temporary)){if(files.findAny().isPresent())throw new IOException("Unexpected count-sort temporary member retained");}Files.delete(temporary);}
    }
    private static Scan scan(Path path,Table features,Table barcodes,int[] columnMap,Path temporary,Limits limits,Runnable cancellation,Map<Path,State> states)throws IOException {
        Files.createDirectory(temporary);var sorted=SortingCollection.newInstance(Entry.class,new Codec(limits.numericCharacters+32),ORDER,limits.sortMemoryRecords,temporary);
        sorted.setDestructiveIteration(false);long count=0,zeros=0,encoded=0;Pin identity;int nr,nc;
        BigDecimal[] rowTotals=new BigDecimal[features.originalRows.size()],columnTotals=new BigDecimal[barcodes.originalRows.size()];
        Arrays.fill(rowTotals,BigDecimal.ZERO);Arrays.fill(columnTotals,BigDecimal.ZERO);BigDecimal total=BigDecimal.ZERO;
        try(var input=new Lines(path,limits,cancellation)){
            String header=input.line();if(header==null)throw new IOException("Missing complete MatrixMarket header");
            String[] h=header.trim().split("\\s+");
            if(h.length!=5||!h[0].equals("%%MatrixMarket")||!h[1].equalsIgnoreCase("matrix")||!h[2].equalsIgnoreCase("coordinate")
                    ||!Set.of("integer","real").contains(h[3].toLowerCase(Locale.ROOT))||!h[4].equalsIgnoreCase("general"))throw new IOException("Unsupported original STARsolo MatrixMarket header; no numeric/format conversion inferred");
            boolean integral=h[3].equalsIgnoreCase("integer");String line=nextData(input);if(line==null)throw new IOException("Missing complete matrix dimensions");
            String[] dimensions=line.trim().split("\\s+");if(dimensions.length!=3)throw new IOException("Invalid matrix dimension declaration");
            nr=axis(dimensions[0],features.originalRows.size());nc=axis(dimensions[1],barcodes.originalRows.size());long declared=unsigned(dimensions[2],limits.storedEntries);
            while((line=nextData(input))!=null){
                cancellation.run();if(count>=declared)throw new IOException("More original stored matrix entries than declared; no prefix admitted");
                String[] p=line.trim().split("\\s+");if(p.length!=3)throw new IOException("Malformed complete source matrix coordinate row");
                int r=(int)unsigned(p[0],nr)-1,c=(int)unsigned(p[1],nc)-1;if(r<0||c<0)throw new IOException("Matrix coordinates must be one-based and within both complete axes");
                BigDecimal value=number(p[2],integral,limits);if(value.signum()<0)throw new IOException("Negative original molecule count; retain source output and admit no complete count result");
                String canonical=value.stripTrailingZeros().toString();encoded=Math.addExact(encoded,12L+canonical.length());
                if(encoded>limits.scratchBytes)throw new IOException("Complete count-sort payload exceeds declared scratch capacity");
                sorted.add(new Entry(columnMap==null?c:columnMap[c],r,canonical));
                rowTotals[r]=rowTotals[r].add(value);columnTotals[c]=columnTotals[c].add(value);total=total.add(value);
                if(value.signum()==0)zeros++;count++;if(count%8192==0)sortCapacity(temporary,limits);
            }
            if(count!=declared)throw new IOException("Missing original stored matrix entries; no truncated result admitted");
            identity=input.finished();states.put(path,input.state);
        }
        sorted.doneAdding();sortCapacity(temporary,limits);MessageDigest numeric=sha();Entry previous=null;
        try(var iterator=sorted.iterator()){
            while(iterator.hasNext()){
                cancellation.run();Entry e=iterator.next();
                if(previous!=null&&ORDER.compare(previous,e)==0)throw new IOException("Duplicate original matrix coordinate; retain both records rather than silently summing or dropping them");
                if(new BigDecimal(e.value).signum()!=0)hash(numeric,e.column+"\t"+e.row+"\t"+e.value);
                previous=e;
            }
        }
        var report=new Matrix(identity,nr,nc,count,zeros,count-zeros,total.stripTrailingZeros().toString(),decimalStrings(rowTotals),decimalStrings(columnTotals),HexFormat.of().formatHex(numeric.digest()));
        return new Scan(report,sorted,temporary);
    }
    private static List<String> decimalStrings(BigDecimal[] values){return Arrays.stream(values).map(v->v.stripTrailingZeros().toString()).toList();}
    private static String nextData(Lines input)throws IOException {String line;while((line=input.line())!=null)if(!line.isBlank()&&!line.stripLeading().startsWith("%"))return line;return null;}
    private static int axis(String token,int expected)throws IOException {long value=unsigned(token,Integer.MAX_VALUE);if(value!=expected)throw new IOException("Declared matrix dimension differs from complete original feature/barcode table");return(int)value;}
    private static long unsigned(String token,long maximum)throws IOException {
        if(!token.matches("\\+?[0-9]+"))throw new IOException("Invalid exact original matrix integer");
        try{long n=Long.parseLong(token);if(n<0||n>maximum)throw new IOException("Complete matrix integer exceeds declared capacity");return n;}catch(NumberFormatException invalid){throw new IOException("Complete matrix integer exceeds exact native capacity",invalid);}
    }
    private static BigDecimal number(String token,boolean integral,Limits limits)throws IOException {
        if(token.length()>limits.numericCharacters||!token.matches(integral?"[+-]?[0-9]+":"[+-]?(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[eE][+-]?[0-9]+)?"))throw new IOException("Invalid, nonfinite or oversized original matrix numeric token; no NaN/Inf replacement");
        try{BigDecimal n=new BigDecimal(token);if(n.precision()>limits.numericCharacters||Math.abs((long)n.scale())>limits.numericScale)throw new IOException("Original exact count precision/scale exceeds declared capacity");return n;}catch(NumberFormatException invalid){throw new IOException("Invalid original exact count",invalid);}
    }
    private static void sortCapacity(Path temporary,Limits limits)throws IOException {
        long bytes=0;int files=0;try(var stream=Files.list(temporary)){for(Path p:stream.toList()){
            if(!Files.isRegularFile(p,LinkOption.NOFOLLOW_LINKS))throw new IOException("Unexpected nonregular count-sort member");
            bytes=Math.addExact(bytes,Files.size(p));if(++files>limits.scratchFiles||bytes>limits.scratchBytes)throw new IOException("Complete count-sort files/bytes exceed declared capacity");
        }}
    }
    private static void compare(Scan raw,Scan filtered,boolean[] selected)throws IOException {
        try(var a=raw.entries.iterator();var b=filtered.entries.iterator()){
            Entry x=nextNonzero(a,selected),y=nextNonzero(b,null);
            while(x!=null&&y!=null){
                if(ORDER.compare(x,y)!=0||new BigDecimal(x.value).compareTo(new BigDecimal(y.value))!=0)throw new IOException("An original filtered count differs from its exact raw feature/barcode value");
                x=nextNonzero(a,selected);y=nextNonzero(b,null);
            }
            if(x!=null||y!=null)throw new IOException("Filtered source matrix omits/adds a nonzero raw count; no inferred repair");
        }
    }
    private static Entry nextNonzero(Iterator<Entry> entries,boolean[] selected){while(entries.hasNext()){Entry e=entries.next();if((selected==null||selected[e.column])&&new BigDecimal(e.value).signum()!=0)return e;}return null;}
    private static MessageDigest sha(){try{return MessageDigest.getInstance("SHA-256");}catch(NoSuchAlgorithmException impossible){throw new AssertionError(impossible);}}
    private static void hash(MessageDigest digest,String value){byte[] raw=value.getBytes(StandardCharsets.UTF_8);digest.update(ByteBuffer.allocate(4).putInt(raw.length).array());digest.update(raw);}
    private record State(long bytes,Object key,java.nio.file.attribute.FileTime modified) {
        void verify(Path path)throws IOException {
            var after=Files.readAttributes(path,BasicFileAttributes.class,LinkOption.NOFOLLOW_LINKS);
            if(!after.isRegularFile()||!path.toRealPath().equals(path)||bytes!=after.size()||!Objects.equals(key,after.fileKey())||!modified.equals(after.lastModifiedTime()))throw new IOException("Original complete count file changed during native audit: "+path);
        }
    }
    private static final class Lines implements AutoCloseable {
        final Path path;final Limits limits;final Runnable cancellation;final State state;final MessageDigest digest=sha();final InputStream stream;long read;boolean eof;
        Lines(Path supplied,Limits limits,Runnable cancellation)throws IOException {
            path=supplied.toAbsolutePath().normalize();this.limits=limits;this.cancellation=cancellation;
            var before=Files.readAttributes(path,BasicFileAttributes.class,LinkOption.NOFOLLOW_LINKS);
            if(!before.isRegularFile()||!path.toRealPath().equals(path)||before.size()>limits.fileBytes)throw new IOException("Nonregular, linked or oversized complete source count file");
            state=new State(before.size(),before.fileKey(),before.lastModifiedTime());
            stream=new BufferedInputStream(new DigestInputStream(Files.newInputStream(path,LinkOption.NOFOLLOW_LINKS),digest),65536);
        }
        String line()throws IOException {
            cancellation.run();var value=new ByteArrayOutputStream();boolean lf=false;
            for(;;){int b=stream.read();if(b<0){eof=true;break;}if(++read>limits.fileBytes)throw new IOException("Count file grew beyond its complete byte capacity");if(b==10){lf=true;break;}if(value.size()>=limits.lineBytes)throw new IOException("Original count line exceeds declared capacity");value.write(b);}
            byte[] raw=value.toByteArray();if(eof&&raw.length==0)return null;
            int size=raw.length;if(lf&&size>0&&raw[size-1]==13)size--;
            return StandardCharsets.UTF_8.newDecoder().onMalformedInput(CodingErrorAction.REPORT).onUnmappableCharacter(CodingErrorAction.REPORT).decode(ByteBuffer.wrap(raw,0,size)).toString();
        }
        Pin finished()throws IOException {if(!eof||read!=state.bytes)throw new IOException("Count file was not read in its entirety");state.verify(path);return new Pin(read,HexFormat.of().formatHex(digest.digest()));}
        @Override public void close()throws IOException {stream.close();}
    }
    private static final class Codec implements SortingCollection.Codec<Entry> {
        final int maximum;DataInputStream input;DataOutputStream output;Codec(int maximum){this.maximum=maximum;}
        @Override public void setInputStream(InputStream stream){input=new DataInputStream(stream);}
        @Override public void setOutputStream(OutputStream stream){output=new DataOutputStream(stream);}
        @Override public void encode(Entry value){try{byte[] raw=value.value.getBytes(StandardCharsets.US_ASCII);if(raw.length>maximum)throw new IOException("Count sort numeric token exceeds capacity");output.writeInt(value.column);output.writeInt(value.row);output.writeInt(raw.length);output.write(raw);}catch(IOException invalid){throw new UncheckedIOException(invalid);}}
        @Override public Entry decode(){try{int first=input.read();if(first<0)return null;int column=first<<24|input.readUnsignedByte()<<16|input.readUnsignedByte()<<8|input.readUnsignedByte();int row=input.readInt(),length=input.readInt();if(column<0||row<0||length<1||length>maximum)throw new IOException("Invalid complete count-sort record");byte[] raw=input.readNBytes(length);if(raw.length!=length)throw new EOFException("Truncated count-sort record");return new Entry(column,row,new String(raw,StandardCharsets.US_ASCII));}catch(IOException invalid){throw new UncheckedIOException(invalid);}}
        @Override public Codec clone(){return new Codec(maximum);}
    }
}
