/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.sequence;

import htsjdk.samtools.SAMSequenceDictionary;
import htsjdk.samtools.reference.IndexedFastaSequenceFile;
import java.io.*;
import java.math.BigDecimal;
import java.nio.charset.StandardCharsets;
import java.nio.charset.CodingErrorAction;
import java.nio.file.*;
import java.security.*;
import java.util.*;
import java.util.zip.GZIPInputStream;

/** Whole legacy Bismark six-column coverage and seven-column cytosine reports.
 * Source0.16.2/0.20.x use complete three-base contexts: reverse-strand Gs in
 * the first two positions and forward-strand Cs in the last two positions
 * are omitted from the genome-wide report. Non-ACGT context characters are
 * retained under the original wildcard rules and complement transformation.
 * Default overloads use0.16.2. Explicit0.20 release profiles additionally
 * preserve the original unconditional exclusion of the final reference base.
 * Counts and coordinate conventions are explicit; no input row is repaired.
 */
public final class BismarkCytosines {
    private BismarkCytosines() { }
    public enum Coordinates { ONE_BASED, ZERO_BASED }
    public enum Contexts { CG_ONLY, ALL_CX }
    public enum CoveragePopulation { REFERENCE_CONTEXT, ORIGINAL_CPG_FILES }
    public enum Release { BISMARK_0_16_2, BISMARK_0_20_0_TAG, BISMARK_0_20_1 }
    public record CoveredPopulation(long sites,String sha256) { }
    public record Summary(long records,long methylated,long unmethylated,long zeroCoverageSites,
            long boundaryRowsWithoutThreeBaseContext,Map<String,Long> contexts,
            String canonicalRecordsSha256,Map<String,CoveredPopulation> coveredPopulations,
            long sourceExcludedBoundaryRows) {
        public Summary { contexts=Map.copyOf(contexts);coveredPopulations=Map.copyOf(coveredPopulations); }
    }
    private record Site(int position,char strand,String context,String triplet) { }
    private static final BigDecimal PERCENTAGE_TOLERANCE=new BigDecimal("0.00000000001");

    /** Sparse, ordered covered sites. One-based coverage uses equal start/end;
     * zero-based coverage uses half-open single-base intervals. Percentages
     * must match exact count arithmetic within1e-11 percentage points, allowing
     * the original unformatted Perl double-to-text representation. Raw tokens
     * remain represented in the record digest; no percentage is rewritten.
     */
    public static Summary inspectCoverage(Path input,Path fasta,SAMSequenceDictionary dictionary,
            Coordinates coordinates,Contexts mode,long maximumRecords,long maximumFileBytes,
            long maximumContigBases,Runnable cancellation)throws IOException {
        return inspectCoverage(input,fasta,dictionary,coordinates,mode,Release.BISMARK_0_16_2,maximumRecords,maximumFileBytes,maximumContigBases,cancellation);
    }
    public static Summary inspectCoverage(Path input,Path fasta,SAMSequenceDictionary dictionary,
            Coordinates coordinates,Contexts mode,Release release,long maximumRecords,long maximumFileBytes,
            long maximumContigBases,Runnable cancellation)throws IOException {
        return inspectCoverage(input,fasta,dictionary,coordinates,mode,release,CoveragePopulation.REFERENCE_CONTEXT,maximumRecords,maximumFileBytes,maximumContigBases,cancellation);
    }
    /** ORIGINAL_CPG_FILES retains and validates every original coverage row and
     * its raw counts/digest, including calls outside reference CpG sites. Only
     * eligible reference-CG sites enter coveredPopulations for reconciliation
     * with the original CpG genome report. Non-CG context counts remain explicit
     * and unassessed there. The default REFERENCE_CONTEXT mode remains strict.
     */
    public static Summary inspectCoverage(Path input,Path fasta,SAMSequenceDictionary dictionary,
            Coordinates coordinates,Contexts mode,Release release,CoveragePopulation population,
            long maximumRecords,long maximumFileBytes,long maximumContigBases,Runnable cancellation)throws IOException {
        Objects.requireNonNull(release);
        Objects.requireNonNull(population);
        if(population==CoveragePopulation.ORIGINAL_CPG_FILES&&mode!=Contexts.CG_ONLY)throw new IllegalArgumentException("Original CpG-file coverage requires an explicitly CG-only genome report");
        validate(input,dictionary,coordinates,mode,maximumRecords,maximumFileBytes,maximumContigBases);
        var count=new Counter();var closed=new HashSet<String>();String current=null;byte[] bases=null;long previous=0;
        try(var reader=reader(input,maximumFileBytes);var reference=new IndexedFastaSequenceFile(fasta)) {
            for(String line;(line=reader.readLine())!=null;) {
                cancellation.run();String[] f=fields(line,6);long start=integer(f[1]),end=integer(f[2]);
                long position=coordinates==Coordinates.ONE_BASED?start:add(start,1);
                if(position<1||end!=position)throw new IOException("Bismark coverage coordinate convention or single-base interval differs");
                if(!f[0].equals(current)) {
                    if(current!=null)closed.add(current);if(closed.contains(f[0]))throw new IOException("Interleaved original coverage contig");
                    bases=bases(reference,dictionary,f[0],maximumContigBases);current=f[0];previous=0;
                }
                if(position<=previous||position>bases.length)throw new IOException("Duplicate, unsorted or out-of-reference original coverage position");previous=position;
                char nucleotide=upper(bases[(int)position-1]);if(nucleotide!='C'&&nucleotide!='G')throw new IOException("Original coverage reference base is neither C nor G");
                long m=integer(f[4]),u=integer(f[5]),total=add(m,u);if(total==0)throw new IOException("Covered-site percentage has zero count denominator");
                BigDecimal percentage;
                try { if(f[3].length()>128)throw new NumberFormatException("Percentage token capacity");percentage=new BigDecimal(f[3]); }catch(NumberFormatException bad){throw new IOException("Invalid/nonfinite original methylation percentage",bad);}
                if(percentage.precision()>128||Math.abs((long)percentage.scale())>1024)throw new IOException("Original methylation percentage exceeds numeric parser capacity");
                if(percentage.signum()<0||percentage.compareTo(BigDecimal.valueOf(100))>0)throw new IOException("Original methylation percentage outside[0,100]");
                BigDecimal discrepancy=percentage.multiply(BigDecimal.valueOf(total)).subtract(BigDecimal.valueOf(m).multiply(BigDecimal.valueOf(100))).abs();
                if(discrepancy.compareTo(PERCENTAGE_TOLERANCE.multiply(BigDecimal.valueOf(total)))>0)throw new IOException("Original methylation percentage disagrees with complete integer counts");
                Site site=site(bases,(int)position-1);
                if(site==null)count.boundaries=add(count.boundaries,1);
                else {
                    boolean cg=site.context.equals("CG");
                    if(mode==Contexts.CG_ONLY&&!cg&&population==CoveragePopulation.REFERENCE_CONTEXT)throw new IOException("Non-CG covered site in explicitly declared CG-only population");
                    count.contexts.merge(site.context,1L,Math::addExact);
                    if(!eligible(site,bases.length,release))count.sourceExcluded=add(count.sourceExcluded,1);
                    else if(population==CoveragePopulation.REFERENCE_CONTEXT||cg)count.covered(current,site,m,u);
                }
                count.accept(line,m,u,maximumRecords);
            }
        }catch(ArithmeticException bad){throw new IOException("Complete Bismark coverage count overflow; no prefix admitted",bad);}
        return count.summary();
    }

    /** Complete original genome-wide report. Every eligible reference site is
     * required exactly once, including all uncovered zero/zero rows. Contig
     * blocks may follow the original Perl hash order; positions within each
     * block are strictly the source's full reference population. A declared
     * CG-only report is kept distinct from an all-context report.
     */
    public static Summary inspectGenomeWide(Path input,Path fasta,SAMSequenceDictionary dictionary,
            Coordinates coordinates,Contexts mode,long maximumRecords,long maximumFileBytes,
            long maximumContigBases,Runnable cancellation)throws IOException {
        return inspectGenomeWide(input,fasta,dictionary,coordinates,mode,Release.BISMARK_0_16_2,maximumRecords,maximumFileBytes,maximumContigBases,cancellation);
    }
    public static Summary inspectGenomeWide(Path input,Path fasta,SAMSequenceDictionary dictionary,
            Coordinates coordinates,Contexts mode,Release release,long maximumRecords,long maximumFileBytes,
            long maximumContigBases,Runnable cancellation)throws IOException {
        Objects.requireNonNull(release);
        validate(input,dictionary,coordinates,mode,maximumRecords,maximumFileBytes,maximumContigBases);
        var count=new Counter();var seen=new HashSet<String>();String current=null;Cursor cursor=null;
        try(var reader=reader(input,maximumFileBytes);var reference=new IndexedFastaSequenceFile(fasta)) {
            for(String line;(line=reader.readLine())!=null;) {
                cancellation.run();String[] f=fields(line,7);long raw=integer(f[1]),position=coordinates==Coordinates.ONE_BASED?raw:add(raw,1);
                if(!f[0].equals(current)) {
                    if(cursor!=null&&cursor.next()!=null)throw new IOException("Original genome-wide cytosine report omits reference sites");
                    if(!seen.add(f[0]))throw new IOException("Interleaved original genome-wide report contig");
                    cursor=new Cursor(bases(reference,dictionary,f[0],maximumContigBases),mode,release,cancellation);current=f[0];
                }
                Site expected=cursor.next();
                if(expected==null||position!=expected.position||!f[2].equals(String.valueOf(expected.strand))||!f[5].equals(expected.context)||!f[6].equals(expected.triplet))
                    throw new IOException("Original genome-wide cytosine position/strand/context or complete population differs from reference");
                long m=integer(f[3]),u=integer(f[4]);count.contexts.merge(expected.context,1L,Math::addExact);count.covered(current,expected,m,u);count.accept(line,m,u,maximumRecords);
            }
            if(cursor!=null&&cursor.next()!=null)throw new IOException("Original genome-wide cytosine report ends before the complete reference population");
            for(var sequence:dictionary.getSequences())if(!seen.contains(sequence.getSequenceName())) {
                cancellation.run();var absent=new Cursor(bases(reference,dictionary,sequence.getSequenceName(),maximumContigBases),mode,release,cancellation);
                if(absent.next()!=null)throw new IOException("Original genome-wide cytosine report omits an eligible reference contig");
            }
        }catch(ArithmeticException bad){throw new IOException("Complete Bismark cytosine count overflow; no prefix admitted",bad);}
        return count.summary();
    }
    /** Compare every nonzero, three-base-eligible site's literal strand and counts.
     * Digests are per contig so original Perl contig ordering may differ. Sparse
     * boundary calls remain counted in coverage and explicitly unassessed here.
     * Both reports must use the same reference and eligible reconciliation
     * population. ORIGINAL_CPG_FILES explicitly projects only the covered-site
     * witness onto reference CG; all raw non-CG counts remain unassessed in its
     * summary. Equal global totals alone cannot establish agreement.
     */
    public static void reconcile(Summary coverage,Summary genomeWide)throws IOException {
        if(!coverage.coveredPopulations.equals(genomeWide.coveredPopulations))
            throw new IOException("Complete Bismark coverage and genome-wide per-site counts differ");
    }
    private static final class Cursor {
        final byte[] bases;final Contexts mode;final Release release;final Runnable cancellation;int offset;
        Cursor(byte[] bases,Contexts mode,Release release,Runnable cancellation){this.bases=bases;this.mode=mode;this.release=release;this.cancellation=cancellation;}
        Site next(){while(offset<bases.length){if((offset&4095)==0)cancellation.run();Site s=site(bases,offset++);if(s!=null&&eligible(s,bases.length,release)&&(mode==Contexts.ALL_CX||s.context.equals("CG")))return s;}return null;}
    }
    // Both original0.20 archives additionally reject the final reference base
    // unconditionally, even when a reverse-strand G has a complete three-mer.
    // coverage2cytosine says (length($chromosomes{...}) - $pos) == 0 => next.
    private static boolean eligible(Site site,int length,Release release){return release==Release.BISMARK_0_16_2||site.position<length;}
    private static Site site(byte[] sequence,int offset) {
        char base=upper(sequence[offset]);String triplet;char strand;
        if(base=='C') {
            if(offset+2>=sequence.length)return null;
            triplet=""+base+upper(sequence[offset+1])+upper(sequence[offset+2]);strand='+';
        }else if(base=='G') {
            if(offset<2)return null;
            triplet=""+complement(base)+complement(upper(sequence[offset-1]))+complement(upper(sequence[offset-2]));strand='-';
        }else return null;
        String context=triplet.charAt(1)=='G'?"CG":triplet.charAt(2)=='G'?"CHG":"CHH";
        return new Site(offset+1,strand,context,triplet);
    }
    private static char upper(byte b){return Character.toUpperCase((char)(b&255));}
    private static char complement(char c){return switch(c){case'A'->'T';case'C'->'G';case'G'->'C';case'T'->'A';default->c;};}
    private static byte[] bases(IndexedFastaSequenceFile reference,SAMSequenceDictionary dictionary,String contig,long maximum)throws IOException {
        var declaration=dictionary.getSequence(contig);
        if(declaration==null||declaration.getSequenceLength()<1||declaration.getSequenceLength()>maximum)throw new IOException("Unknown or complete reference contig exceeds explicit capacity");
        byte[] result;
        try { result=reference.getSequence(contig).getBases(); }catch(RuntimeException bad){throw new IOException("Whole declared reference contig unavailable",bad);}
        if(result.length!=declaration.getSequenceLength())throw new IOException("Whole reference sequence and declared length differ");return result;
    }
    private static void validate(Path input,SAMSequenceDictionary dictionary,Coordinates coordinates,Contexts mode,long maximumRecords,long maximumFileBytes,long maximumContigBases)throws IOException {
        Objects.requireNonNull(coordinates);Objects.requireNonNull(mode);
        if(dictionary==null||dictionary.isEmpty()||maximumRecords<0||maximumFileBytes<1||maximumContigBases<1||maximumContigBases>Integer.MAX_VALUE)throw new IllegalArgumentException("Complete declared reference and explicit capacities required");
        if(!Files.isRegularFile(input,LinkOption.NOFOLLOW_LINKS)||Files.size(input)>maximumFileBytes)throw new IOException("Complete original Bismark report missing, linked, nonregular or over file capacity");
    }
    private static BoundedLines reader(Path p,long maximumDecodedBytes)throws IOException {
        var raw=new BufferedInputStream(Files.newInputStream(p));raw.mark(2);int a=raw.read(),b=raw.read();raw.reset();
        try{return new BoundedLines(new InputStreamReader(a==31&&b==139?new GZIPInputStream(raw):raw,StandardCharsets.UTF_8.newDecoder().onMalformedInput(CodingErrorAction.REPORT).onUnmappableCharacter(CodingErrorAction.REPORT)),maximumDecodedBytes);}
        catch(IOException|RuntimeException bad){raw.close();throw bad;}
    }
    private static final class BoundedLines implements AutoCloseable {
        final Reader reader;final long maximum;final char[] buffer=new char[8192];int offset,length;long bytes;
        BoundedLines(Reader reader,long maximum){this.reader=reader;this.maximum=maximum;}
        String readLine()throws IOException {
            var text=new StringBuilder();boolean newline=false;
            while(true) {
                if(length<0)break;
                if(offset==length){length=reader.read(buffer);offset=0;if(length<0)break;}
                char c=buffer[offset++];if(c=='\n'){newline=true;break;}
                if(text.length()==1048576)throw new IOException("Original Bismark row exceeds complete parser capacity");text.append(c);
            }
            if(!newline&&text.isEmpty())return null;String result=text.toString();bytes=add(bytes,result.getBytes(StandardCharsets.UTF_8).length+(newline?1L:0L));
            if(bytes>maximum)throw new IOException("Complete decoded original Bismark report exceeds file capacity; no prefix admitted");
            return result.endsWith("\r")?result.substring(0,result.length()-1):result;
        }
        public void close()throws IOException {reader.close();}
    }
    private static String[] fields(String line,int expected)throws IOException {
        if(line.length()>1048576)throw new IOException("Original Bismark report row exceeds complete parser capacity");
        String[] f=line.split("\t",-1);if(f.length!=expected||Arrays.stream(f).anyMatch(String::isEmpty))throw new IOException("Original Bismark report has missing/extra fields; no repair");return f;
    }
    private static long integer(String text)throws IOException {
        if(!text.matches("[0-9]+"))throw new IOException("Original Bismark coordinate/count is missing, negative or nonintegral");
        try{return Long.parseLong(text);}catch(NumberFormatException bad){throw new IOException("Original Bismark count exceeds integer capacity",bad);}
    }
    private static long add(long a,long b){return Math.addExact(a,b);}
    private static final class Counter {
        long rows,methylated,unmethylated,zero,boundaries,sourceExcluded;final Map<String,Long> contexts=new TreeMap<>();final MessageDigest digest;
        final Map<String,MessageDigest> populationDigests=new TreeMap<>();final Map<String,Long> populationSizes=new TreeMap<>();
        Counter(){try{digest=MessageDigest.getInstance("SHA-256");}catch(NoSuchAlgorithmException impossible){throw new AssertionError(impossible);}}
        void covered(String contig,Site site,long m,long u) {
            if(m==0&&u==0)return;
            MessageDigest witness=populationDigests.computeIfAbsent(contig,key->{try{return MessageDigest.getInstance("SHA-256");}catch(NoSuchAlgorithmException impossible){throw new AssertionError(impossible);}});
            String row=contig+"\t"+site.position+"\t"+site.strand+"\t"+m+"\t"+u+"\n";
            witness.update(row.getBytes(StandardCharsets.UTF_8));populationSizes.merge(contig,1L,Math::addExact);
        }
        void accept(String line,long m,long u,long maximum)throws IOException {
            if(rows==maximum)throw new IOException("Complete original Bismark report exceeds record capacity; no prefix admitted");rows=add(rows,1);methylated=add(methylated,m);unmethylated=add(unmethylated,u);if(m==0&&u==0)zero=add(zero,1);
            digest.update(line.getBytes(StandardCharsets.UTF_8));digest.update((byte)'\n');
        }
        Summary summary(){var populations=new TreeMap<String,CoveredPopulation>();populationDigests.forEach((contig,witness)->populations.put(contig,new CoveredPopulation(populationSizes.get(contig),HexFormat.of().formatHex(witness.digest()))));return new Summary(rows,methylated,unmethylated,zero,boundaries,contexts,HexFormat.of().formatHex(digest.digest()),populations,sourceExcluded);}
    }
}
