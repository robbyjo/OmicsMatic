/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.*;
import java.nio.file.*;
import java.nio.file.attribute.BasicFileAttributes;
import java.security.*;
import java.util.*;
import org.jlinalg.genetics.EagleGenotypes;

/** Complete trusted-genotype phase contracts; this class neither infers phase nor
 * certifies biological accuracy. Duplicate input sites and literal sample/allele
 * identities are retained. Gzip members, trailers and physical EOF are consumed.
 * The surrounding workflow must independently capture/recheck input file hashes.
 */
final class WhatsHapVariants {
    private WhatsHapVariants() { }
    record Limits(long fileBytes,long decodedBytes,long variants,long genotypeCalls,int samples,
            int lineCharacters,int headerLines,long headerCharacters,int formatFields,int alternateAlleles,int contigs) {
        Limits {
            if(fileBytes<1||decodedBytes<1||variants<1||genotypeCalls<1||samples<1||samples>1000000
                    ||lineCharacters<64||lineCharacters>100000000||headerLines<1||headerCharacters<1
                    ||formatFields<1||formatFields>65536||alternateAlleles<1||alternateAlleles>65536||contigs<1)
                throw new IllegalArgumentException("Invalid complete WhatsHap VCF capacities");
        }
    }
    record Row(String contig,int position,String id,String reference,String alternate,
            List<EagleGenotypes.Call> calls,List<String> phaseSets,String nonPhasingFields) {
        Row {calls=List.copyOf(calls);phaseSets=List.copyOf(phaseSets);}
        String identity(){return contig+"\t"+position+"\t"+id+"\t"+reference+"\t"+alternate;}
    }
    record Inspection(List<String> samples,long variants,long genotypeCalls,long phasedHeterozygotes,
            long unphasedHeterozygotes,long homozygotes,long haploidCalls,long missingCalls,long partiallyMissingCalls,
            long phasedHeterozygotesWithoutPS,String orderedVariantSha256,String rawGenotypePhaseSha256,
            long decodedBytes,boolean compressed) {
        Inspection {samples=List.copyOf(samples);}
    }
    record Comparison(Inspection input,Inspection output,long nonPhasingSerializationDifferenceRows) { }
    record ReferenceInspection(Inspection variants,long checkedRows,long mismatchRows) { }

    static Inspection inspect(Path path,Limits limits,Runnable cancellation)throws IOException {
        try(var reader=new Reader(path,limits,cancellation)){while(reader.next()!=null){/* consume every original row */}return reader.inspection();}
    }
    static Inspection inspectReference(Path path,Path fasta,htsjdk.samtools.SAMSequenceDictionary dictionary,
            Limits limits,Runnable cancellation)throws IOException {
        return inspectReference(path,fasta,dictionary,limits,true,null,Long.MAX_VALUE,cancellation).variants();
    }
    static ReferenceInspection inspectReference(Path path,Path fasta,htsjdk.samtools.SAMSequenceDictionary dictionary,
            Limits limits,boolean requireMatch,Path newMismatchReport,long maximumMismatches,Runnable cancellation)throws IOException {
        if(fasta==null)return new ReferenceInspection(inspect(path,limits,cancellation),0,0);
        try(var reference=new htsjdk.samtools.reference.IndexedFastaSequenceFile(fasta);var reader=new Reader(path,limits,cancellation);
                Writer report=newMismatchReport==null?Writer.nullWriter():Files.newBufferedWriter(newMismatchReport,StandardCharsets.UTF_8,StandardOpenOption.CREATE_NEW)) {
            report.write("#contig\tposition\tVCF_REF\tFASTA_REF\n");long checked=0,mismatches=0;
            for(Row row;(row=reader.next())!=null;) {
                cancellation.run();var contig=dictionary.getSequence(row.contig());long end=(long)row.position()+row.reference().length()-1;
                if(contig==null||end>contig.getSequenceLength()||!row.reference().matches("[A-Za-z]+"))throw new IOException("Literal original VCF REF/coordinate does not fit the explicit local reference");
                String bases=new String(reference.getSubsequenceAt(row.contig(),row.position(),end).getBases(),StandardCharsets.US_ASCII);
                checked++;
                if(!bases.equalsIgnoreCase(row.reference())) {
                    if(mismatches==maximumMismatches)throw new IOException("Complete reference-mismatch report exceeds declared capacity; no truncated report admitted");mismatches++;
                    report.write(row.contig()+"\t"+row.position()+"\t"+row.reference()+"\t"+bases+"\n");
                    if(requireMatch)throw new IOException("Original VCF REF differs from explicit literal local FASTA at "+row.contig()+":"+row.position());
                }
            }
            return new ReferenceInspection(reader.inspection(),checked,mismatches);
        }catch(RuntimeException invalid){throw new IOException("Whole original VCF/reference validation failed",invalid);}
    }
    static Comparison compareTrustedPhase(Path input,Path output,Limits limits,Runnable cancellation)throws IOException {
        try(var before=new Reader(input,limits,cancellation);var after=new Reader(output,limits,cancellation)) {
            if(!before.samples.equals(after.samples))throw new IOException("WhatsHap changed complete literal VCF sample identities/order");
            long serialized=0;
            for(;;) {
                Row a=before.next(),b=after.next();
                if(a==null||b==null){if(a!=null||b!=null)throw new IOException("WhatsHap changed complete variant row population");break;}
                if(!a.identity().equals(b.identity()))throw new IOException("WhatsHap changed ordered literal variant/allele identity");
                for(int s=0;s<a.calls.size();s++) {
                    var first=new ArrayList<>(a.calls.get(s).alleles());var second=new ArrayList<>(b.calls.get(s).alleles());Collections.sort(first);Collections.sort(second);
                    if(!first.equals(second))throw new IOException("Trusted-genotype WhatsHap changed an allele, missingness or ploidy at "+a.contig+":"+a.position+" sample "+before.samples.get(s));
                }
                if(!a.nonPhasingFields.equals(b.nonPhasingFields))serialized=Math.addExact(serialized,1);
            }
            return new Comparison(before.inspection(),after.inspection(),serialized);
        }catch(ArithmeticException invalid){throw new IOException("Complete WhatsHap population counter exceeded capacity",invalid);}
    }
    private static MessageDigest digest(){try{return MessageDigest.getInstance("SHA-256");}catch(NoSuchAlgorithmException impossible){throw new AssertionError(impossible);}}
    private static void frame(MessageDigest digest,String text){byte[] bytes=text.getBytes(StandardCharsets.UTF_8);digest.update(java.nio.ByteBuffer.allocate(4).putInt(bytes.length).array());digest.update(bytes);}

    private static final class Reader implements AutoCloseable {
        private final Path path;private final Limits limits;private final Runnable check;private final BasicFileAttributes initial;
        private final Text lines;private final List<String> samples;private final MessageDigest variantsHash=digest(),callsHash=digest();
        private final Set<String> seenContigs=new HashSet<>();private String contig;private int previousPosition;
        private long rows,calls,phased,unphased,homozygous,haploid,missing,partial,withoutPS;private boolean complete,failed;
        Reader(Path supplied,Limits limits,Runnable check)throws IOException {
            this.path=supplied.toAbsolutePath().normalize();this.limits=Objects.requireNonNull(limits);this.check=Objects.requireNonNull(check);check.run();
            initial=Files.readAttributes(path,BasicFileAttributes.class,LinkOption.NOFOLLOW_LINKS);
            if(!initial.isRegularFile()||initial.size()>limits.fileBytes||!path.toRealPath().equals(path))throw new IOException("Require a whole canonical regular WhatsHap VCF within declared byte capacity");
            lines=new Text(path,limits,check);
            try {
                String line=lines.next();if(line==null||!line.matches("##fileformat=VCFv4[.][0-9]+"))throw new IOException("Require original VCFv4 first header; no BOM/identifier repair");
                long characters=0;int count=0;List<String> found=null;
                for(;;) {
                    if(++count>limits.headerLines||line.length()>limits.headerCharacters-characters)throw new IOException("Complete WhatsHap VCF header capacity exceeded");characters+=line.length();
                    if(!line.startsWith("##")) {
                        String[] f=line.split("\t",-1);String[] fixed={"#CHROM","POS","ID","REF","ALT","QUAL","FILTER","INFO","FORMAT"};
                        if(f.length<10||f.length-9>limits.samples)throw new IOException("Require complete bounded VCF genotype sample population");
                        for(int i=0;i<fixed.length;i++)if(!f[i].equals(fixed[i]))throw new IOException("Invalid fixed VCF header");
                        found=List.of(Arrays.copyOfRange(f,9,f.length));if(new HashSet<>(found).size()!=found.size()||found.stream().anyMatch(String::isEmpty))throw new IOException("Require distinct nonempty literal VCF sample IDs");break;
                    }
                    line=lines.next();if(line==null)throw new IOException("Missing whole VCF sample header");
                }
                samples=found;for(String sample:samples){frame(variantsHash,sample);frame(callsHash,sample);}
            }catch(IOException|RuntimeException bad){try{lines.close();}catch(IOException closing){bad.addSuppressed(closing);}throw bad;}
        }
        Row next()throws IOException {
            if(failed)throw new IOException("Failed WhatsHap VCF scans cannot continue");if(complete)return null;
            try {
                check.run();String line=lines.next();
                if(line==null){var now=Files.readAttributes(path,BasicFileAttributes.class,LinkOption.NOFOLLOW_LINKS);if(now.size()!=initial.size()||!now.lastModifiedTime().equals(initial.lastModifiedTime())||!Objects.equals(now.fileKey(),initial.fileKey())||!path.toRealPath().equals(path))throw new IOException("Original WhatsHap VCF changed while reading");complete=true;return null;}
                if(rows==limits.variants||calls>limits.genotypeCalls-samples.size())throw new IOException("Whole WhatsHap VCF row/genotype capacity exceeded; no prefix admitted");
                String[] f=line.split("\t",-1);if(f.length!=samples.size()+9||f[0].isEmpty()||f[2].isEmpty()||f[3].isEmpty()||f[3].equals(".")||f[4].isEmpty())throw new IOException("Malformed complete WhatsHap VCF row");
                if(!f[1].matches("[0-9]+"))throw new IOException("Invalid positive VCF position");int position=Integer.parseInt(f[1]);if(position<1)throw new IOException("Require positive VCF position");
                if(!f[0].equals(contig)){if(!seenContigs.add(f[0])||seenContigs.size()>limits.contigs)throw new IOException("VCF contig reappears or exceeds declared dictionary capacity");contig=f[0];previousPosition=0;}
                if(position<previousPosition)throw new IOException("Original VCF positions decrease");previousPosition=position;
                String[] alts=f[4].equals(".")?new String[0]:f[4].split(",",-1);if(alts.length>limits.alternateAlleles||Arrays.stream(alts).anyMatch(String::isEmpty))throw new IOException("Invalid ALT/complete allele capacity");
                String[] formats=f[8].split(":",-1);if(formats.length>limits.formatFields||new HashSet<>(List.of(formats)).size()!=formats.length||Arrays.stream(formats).anyMatch(String::isEmpty))throw new IOException("Invalid or repeated complete FORMAT fields");
                int gt=Arrays.asList(formats).indexOf("GT"),ps=Arrays.asList(formats).indexOf("PS");if(gt<0)throw new IOException("Require literal GT; no dosage/genotype inference");
                var genotypes=new ArrayList<EagleGenotypes.Call>();var phases=new ArrayList<String>();var metadata=digest();for(int i=5;i<=7;i++)frame(metadata,f[i]);
                for(int i=0;i<samples.size();i++) {
                    check.run();String[] values=f[i+9].split(":",-1);if(values.length>formats.length||gt>=values.length)throw new IOException("GT absent or complete sample field width differs");
                    var call=EagleGenotypes.parse(values[gt],alts.length);genotypes.add(call);String phase=ps>=0&&ps<values.length?values[ps]:".";phases.add(phase);frame(callsHash,values[gt]);frame(callsHash,phase);
                    if(call.missing()){missing++;if(call.partiallyMissing())partial++;}
                    else if(call.ploidy()==2&& !call.alleles().get(0).equals(call.alleles().get(1))){if(call.phased()){phased++;if(phase.equals("."))withoutPS++;}else unphased++;}
                    else if(call.ploidy()==1)haploid++;else homozygous++;
                    var remaining=new TreeMap<String,String>();for(int j=0;j<formats.length;j++)if(!Set.of("GT","PS","HP").contains(formats[j]))remaining.put(formats[j],j<values.length?values[j]:".");frame(metadata,samples.get(i));for(var entry:remaining.entrySet()){frame(metadata,entry.getKey());frame(metadata,entry.getValue());}
                }
                var result=new Row(f[0],position,f[2],f[3],f[4],genotypes,phases,HexFormat.of().formatHex(metadata.digest()));frame(variantsHash,result.identity());rows++;calls+=samples.size();return result;
            }catch(IOException|RuntimeException bad){failed=true;if(bad instanceof IOException io)throw io;throw new IOException("Invalid whole WhatsHap VCF at row "+(rows+1),bad);}
        }
        Inspection inspection()throws IOException {if(!complete||failed)throw new IOException("No complete WhatsHap VCF result before checked physical EOF");return new Inspection(samples,rows,calls,phased,unphased,homozygous,haploid,missing,partial,withoutPS,HexFormat.of().formatHex(variantsHash.digest()),HexFormat.of().formatHex(callsHash.digest()),lines.bytes.count,lines.compressed);}
        @Override public void close()throws IOException{lines.close();}
    }
    private static final class ByteLimit extends FilterInputStream {
        private final long maximum;private long count;
        ByteLimit(InputStream input,long maximum){super(input);this.maximum=maximum;}
        private void add(int n)throws IOException{if(n>0){if(n>maximum-count)throw new IOException("Whole WhatsHap VCF decoded-byte capacity exceeded");count+=n;}}
        @Override public int read()throws IOException{int n=in.read();if(n>=0)add(1);return n;}
        @Override public int read(byte[] b,int offset,int length)throws IOException{int n=in.read(b,offset,length);add(n);return n;}
    }
    private static final class Text implements AutoCloseable {
        private final java.io.Reader reader;private final ByteLimit bytes;private final boolean compressed;private final Limits limits;private final Runnable check;
        private final char[] buffer=new char[8192];private int index,size;private boolean end;
        Text(Path path,Limits limits,Runnable check)throws IOException {
            this.limits=limits;this.check=check;var raw=new BufferedInputStream(Files.newInputStream(path));
            try{raw.mark(2);int a=raw.read(),b=raw.read();raw.reset();compressed=a==31&&b==139;bytes=new ByteLimit(compressed?new RepeatGzip(raw,check):raw,limits.decodedBytes);reader=new InputStreamReader(bytes,StandardCharsets.UTF_8.newDecoder().onMalformedInput(CodingErrorAction.REPORT).onUnmappableCharacter(CodingErrorAction.REPORT));}
            catch(IOException|RuntimeException bad){raw.close();throw bad;}
        }
        String next()throws IOException {
            if(end)return null;var value=new StringBuilder();
            for(;;) {
                if(index==size){check.run();size=reader.read(buffer);index=0;if(size<0){end=true;return value.isEmpty()?null:line(value);}if(size==0)continue;}
                char c=buffer[index++];if(c=='\n')return line(value);if(value.length()==limits.lineCharacters)throw new IOException("Whole WhatsHap VCF line capacity exceeded");if(Character.isISOControl(c)&&c!='\t'&&c!='\r')throw new IOException("Invalid control character in original VCF");value.append(c);
            }
        }
        private static String line(StringBuilder value)throws IOException {if(!value.isEmpty()&&value.charAt(value.length()-1)=='\r')value.setLength(value.length()-1);if(value.indexOf("\r")>=0)throw new IOException("Embedded VCF carriage return");return value.toString();}
        @Override public void close()throws IOException{reader.close();}
    }
}
