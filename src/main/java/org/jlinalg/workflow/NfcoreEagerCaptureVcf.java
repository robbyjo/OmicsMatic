/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.workflow;

import htsjdk.samtools.reference.FastaSequenceIndexEntry;
import htsjdk.samtools.reference.IndexedFastaSequenceFile;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.security.MessageDigest;
import java.util.*;
import java.util.zip.GZIPInputStream;
import org.jlinalg.sequence.FastaIndexes;

/** Complete declared-cohort checks for the original eager/private UG3.8 SNP all-sites profile.
 * This validates emitted data, not UnifiedGenotyper's likelihood or calling model. */
public final class NfcoreEagerCaptureVcf {
    private NfcoreEagerCaptureVcf() { }
    public static final String GATK_VERSION="3.8-1-0-gf15c1c3ef";
    public static final class UnsupportedProfileException extends IOException {
        private static final long serialVersionUID=1L;
        public UnsupportedProfileException(String message) {super(message);}
    }
    public record Input(Path vcf,Path originalBcftoolsStats) {
        public Input {Objects.requireNonNull(vcf);Objects.requireNonNull(originalBcftoolsStats);}
    }
    public record Limits(long maximumReferenceBases,long maximumRowsPerSample,long maximumStatsLines,int maximumSamples,
                         int maximumLineCharacters,int maximumHeaderLines) {
        public Limits {
            if(maximumReferenceBases<1||maximumRowsPerSample<1||maximumStatsLines<1||maximumSamples<1||maximumLineCharacters<128||maximumHeaderLines<1)
                throw new IllegalArgumentException("Positive complete-population capacities required");
        }
    }
    public record Sample(String id,long rows,long snpRows,long noAlternateRows,long multiallelicRows,
                         long noCallRows,long missingQualityRows,long missingNumericTokens,
                         long zeroAdPositiveDepthRows,Map<String,Long> genotypes,Map<String,Long> filters,
                         Map<String,Long> originalBcftoolsCounts,String originalCommandHeader,String orderedRowsSha256) { }
    public record Result(long referenceBases,int referenceContigs,List<Sample> samples,List<String> warnings) { }

    /** Stream every row and check every reference position. No filtering, index file or output rewriting occurs. */
    public static Result inspect(Path reference,Map<String,Input> cohort,Limits limits)throws IOException {
        Objects.requireNonNull(reference);Objects.requireNonNull(cohort);Objects.requireNonNull(limits);
        if(cohort.isEmpty()||cohort.size()>limits.maximumSamples())throw new IOException("Complete declared sample capacity exceeded or cohort empty");
        for(var entry:cohort.entrySet())if(entry.getKey()==null||entry.getKey().isBlank()||entry.getKey().chars().anyMatch(c->c<32||c==127)||entry.getValue()==null)
            throw new IOException("Literal nonempty sample IDs and complete VCF/stats inputs required");
        var index=FastaIndexes.build(reference);var contigs=new ArrayList<FastaSequenceIndexEntry>();long bases=0;
        for(var entry:index) {
            bases=add(bases,entry.getSize());if(bases>limits.maximumReferenceBases())throw new IOException("Complete reference-base capacity exceeded");contigs.add(entry);
        }
        if(contigs.isEmpty())throw new IOException("Complete nonempty reference required");
        var samples=new ArrayList<Sample>();var warnings=new ArrayList<String>();
        try(var fasta=new IndexedFastaSequenceFile(reference,index)) {
            for(var entry:cohort.entrySet())samples.add(sample(entry.getKey(),entry.getValue(),contigs,fasta,limits));
        }catch(RuntimeException failure){throw new IOException("Invalid complete reference/VCF data: "+failure.getMessage(),failure);}
        for(var sample:samples) {
            if(sample.noCallRows()>0)warnings.add(sample.id()+": retained "+sample.noCallRows()+" original no-call genotypes; missing calls are not reference calls or biological absence.");
            if(sample.zeroAdPositiveDepthRows()>0)warnings.add(sample.id()+": retained "+sample.zeroAdPositiveDepthRows()+" rows with zero AD and positive DP; AD is not repaired from DP.");
            if(sample.missingNumericTokens()>0)warnings.add(sample.id()+": retained "+sample.missingNumericTokens()+" original missing numeric tokens.");
        }
        warnings.add("Selected complete SNP/all-reference/diploid data contracts only. No independent UG likelihood/calling equivalence, runtime authentication, whole eager workflow or biological result is established.");
        return new Result(bases,contigs.size(),List.copyOf(samples),List.copyOf(warnings));
    }

    private static Sample sample(String id,Input input,List<FastaSequenceIndexEntry> contigs,
                                 IndexedFastaSequenceFile fasta,Limits limits)throws IOException {
        long rows=0,snps=0,noAlt=0,multi=0,noCall=0,missingQual=0,missing=0,zeroAdDp=0;
        var genotypes=new LinkedHashMap<String,Long>();var filters=new LinkedHashMap<String,Long>();
        String command=null;boolean columns=false,format=false;int headers=0,contigIndex=0;long expectedPosition=1;
        MessageDigest ordered=digest();
        String cachedContig=null;long cacheStart=0;byte[] cache=new byte[0];
        try(var reader=reader(input.vcf())) {
            for(String line;(line=line(reader,limits.maximumLineCharacters()))!=null;) {
                interrupted();
                if(line.chars().anyMatch(c->c<32&&c!='\t'||c==127))throw new IOException("Control character in original VCF line");
                if(line.startsWith("#")) {
                    if(columns)throw new IOException("VCF header appears after the sample header/data");
                    if(++headers>limits.maximumHeaderLines())throw new IOException("Complete VCF header capacity exceeded");
                    if(line.startsWith("##fileformat=")) {
                        if(format)throw new IOException("Duplicate original VCF format declaration");
                        if(!Set.of("##fileformat=VCFv4.1","##fileformat=VCFv4.2").contains(line))throw new UnsupportedProfileException("Unsupported original VCF format declaration");
                        format=true;
                    }else if(line.startsWith("##GATKCommandLine.UnifiedGenotyper=")) {
                        if(command!=null)throw new IOException("Duplicate original UnifiedGenotyper command declaration");command=line;
                    }else if(line.startsWith("#CHROM\t")) {
                        String expected="#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"+id;
                        if(!line.equals(expected))throw new IOException("Complete original one-sample VCF header differs from declared sample: "+id);
                        requireProfile(format,command);columns=true;
                    }else if(!line.startsWith("##"))throw new IOException("Unrecognized original VCF header");
                    continue;
                }
                if(!columns)throw new IOException("Original VCF sample header absent before data");
                if(++rows>limits.maximumRowsPerSample())throw new IOException("Complete VCF row capacity exceeded for "+id);
                String[] fields=line.split("\t",-1);if(fields.length!=10)throw new IOException("Complete original VCF requires ten literal fields");
                ordered.update(line.getBytes(StandardCharsets.UTF_8));ordered.update((byte)'\n');
                if(contigIndex>=contigs.size())throw new IOException("VCF has records beyond complete reference population");
                var contig=contigs.get(contigIndex);long position=positive(fields[1],"POS");
                if(!fields[0].equals(contig.getContig())||position!=expectedPosition)throw new IOException("Missing, duplicate, reordered or foreign reference position in "+id+": "+fields[0]+":"+position);
                String ref=fields[3];if(ref.length()!=1||"ACGTNacgtn".indexOf(ref.charAt(0))<0)throw new IOException("Original SNP-profile REF must contain one nucleotide");
                if(!fields[0].equals(cachedContig)||position<cacheStart||position>=cacheStart+cache.length) {
                    cacheStart=position;long end=position+Math.min(65535,contig.getSize()-position);
                    cache=fasta.getSubsequenceAt(fields[0],position,end).getBases();cachedContig=fields[0];
                }
                if(Character.toUpperCase(ref.charAt(0))!=Character.toUpperCase((char)cache[(int)(position-cacheStart)]))throw new IOException("Original VCF REF disagrees with the actual reference at "+fields[0]+":"+position);
                String[] alts=fields[4].equals(".")?new String[0]:fields[4].split(",",-1);var unique=new HashSet<String>();
                for(String alt:alts)if(alt.length()!=1||"ACGT".indexOf(alt.charAt(0))<0||alt.equalsIgnoreCase(ref)||!unique.add(alt))throw new IOException("Invalid, duplicate or non-SNP original ALT allele");
                if(alts.length==0)noAlt++;else snps++;if(alts.length>1)multi++;
                if(fields[2].isEmpty()||fields[6].isEmpty()||fields[7].isEmpty())throw new IOException("Empty literal VCF ID/FILTER/INFO field");
                if(fields[5].equals("."))missingQual++;else finiteQuality(fields[5]);
                increment(filters,fields[6]);
                String[] keys=fields[8].split(":",-1),values=fields[9].split(":",-1);
                if(keys.length!=values.length||keys.length==0||!keys[0].equals("GT")||new HashSet<>(Arrays.asList(keys)).size()!=keys.length||Arrays.asList(keys).contains(""))throw new IOException("Original FORMAT/GT fields are incomplete or duplicated");
                var data=new LinkedHashMap<String,String>();for(int i=0;i<keys.length;i++){if(values[i].isEmpty())throw new IOException("Empty original FORMAT token");data.put(keys[i],values[i]);}
                String gt=data.get("GT");String[] alleles=gt.split("[/|]",-1);
                if(alleles.length!=2||gt.chars().filter(c->c=='/'||c=='|').count()!=1)throw new IOException("Original diploid GT population is unassessable");
                int absent=0;for(String allele:alleles){if(allele.equals("."))absent++;else if(nonnegative(allele,"GT")>alts.length)throw new IOException("GT allele index exceeds complete original ALT population");}
                if(absent==2)noCall++;else if(absent!=0)throw new IOException("Partly missing GT is outside the selected original complete-call/no-call contract");
                increment(genotypes,gt);
                Long dp=null;
                for(String name:List.of("DP","GQ"))if(data.containsKey(name)) {
                    String token=data.get(name);if(token.equals("."))missing++;else {long value=nonnegative(token,name);if(name.equals("DP"))dp=value;}
                }
                if(data.containsKey("AD")) {
                    String token=data.get("AD");
                    if(token.equals("."))missing++;
                    else {
                        String[] counts=token.split(",",-1);if(counts.length!=alts.length+1)throw new IOException("Complete original AD allele cardinality differs");
                        long sum=0;boolean known=true;
                        for(String count:counts)if(count.equals(".")){missing++;known=false;}else sum=add(sum,nonnegative(count,"AD"));
                        if(known&&sum==0&&dp!=null&&dp>0)zeroAdDp++;
                    }
                }
                if(data.containsKey("PL")) {
                    String token=data.get("PL");
                    if(token.equals("."))missing++;
                    else {
                        String[] likelihoods=token.split(",",-1);int count=(alts.length+1)*(alts.length+2)/2;
                        if(likelihoods.length!=count)throw new IOException("Complete original diploid PL cardinality differs");
                        for(String value:likelihoods)if(value.equals("."))missing++;else nonnegative(value,"PL");
                    }
                }
                expectedPosition++;
                if(expectedPosition>contig.getSize()){contigIndex++;expectedPosition=1;}
            }
        }
        requireProfile(format,command);
        if(!columns||contigIndex!=contigs.size()||expectedPosition!=1)throw new IOException("Original all-sites VCF ended before the complete reference population: "+id);
        Map<String,Long> stats=stats(input.originalBcftoolsStats(),limits);
        var expected=new LinkedHashMap<String,Long>();expected.put("number of samples:",1L);expected.put("number of records:",rows);
        expected.put("number of no-ALTs:",noAlt);expected.put("number of SNPs:",snps);expected.put("number of MNPs:",0L);
        expected.put("number of indels:",0L);expected.put("number of others:",0L);expected.put("number of multiallelic sites:",multi);expected.put("number of multiallelic SNP sites:",multi);
        if(!stats.equals(expected))throw new IOException("Complete original bcftools summary counts disagree with the full VCF: "+id);
        return new Sample(id,rows,snps,noAlt,multi,noCall,missingQual,missing,zeroAdDp,
            Collections.unmodifiableMap(genotypes),Collections.unmodifiableMap(filters),Collections.unmodifiableMap(stats),command,HexFormat.of().formatHex(ordered.digest()));
    }

    private static void requireProfile(boolean format,String command)throws IOException {
        if(!format||command==null)throw new UnsupportedProfileException("Original VCF format/UnifiedGenotyper profile declaration is absent");
        for(String token:List.of("Version="+GATK_VERSION,"genotype_likelihoods_model=SNP","sample_ploidy=2","output_mode=EMIT_ALL_SITES"))
            if(!java.util.regex.Pattern.compile("(?<![A-Za-z0-9_])"+java.util.regex.Pattern.quote(token)+"(?=[\\s,>]|$)").matcher(command).find())
                throw new UnsupportedProfileException("Unsupported original source profile; required literal declaration: "+token);
    }
    private static Map<String,Long> stats(Path path,Limits limits)throws IOException {
        var values=new LinkedHashMap<String,Long>();long rows=0;
        try(var reader=reader(path)) {
            for(String line;(line=line(reader,limits.maximumLineCharacters()))!=null;) {
                interrupted();if(++rows>limits.maximumStatsLines())throw new IOException("Complete original bcftools table capacity exceeded");
                if(!line.startsWith("SN\t"))continue;String[] fields=line.split("\t",-1);
                if(fields.length!=4||!fields[1].equals("0")||values.putIfAbsent(fields[2],nonnegative(fields[3],"bcftools SN"))!=null)throw new IOException("Duplicate, malformed or multi-population original bcftools summary");
            }
        }return values;
    }
    private static BufferedReader reader(Path path)throws IOException {
        var stream=new PushbackInputStream(new BufferedInputStream(Files.newInputStream(path)),2);
        try {byte[] magic=stream.readNBytes(2);stream.unread(magic);InputStream decoded=magic.length==2&&(magic[0]&255)==31&&(magic[1]&255)==139?new GZIPInputStream(stream):stream;
            return new BufferedReader(new InputStreamReader(decoded,StandardCharsets.UTF_8.newDecoder().onMalformedInput(java.nio.charset.CodingErrorAction.REPORT).onUnmappableCharacter(java.nio.charset.CodingErrorAction.REPORT)));
        }catch(IOException|RuntimeException failure){stream.close();throw failure;}
    }
    private static String line(Reader reader,int limit)throws IOException {
        var text=new StringBuilder();for(int c;(c=reader.read())!=-1;){if(c=='\n'){if(!text.isEmpty()&&text.charAt(text.length()-1)=='\r')text.setLength(text.length()-1);return text.toString();}if(text.length()>=limit)throw new IOException("Complete source line capacity exceeded");text.append((char)c);}return text.isEmpty()?null:text.toString();
    }
    private static long nonnegative(String text,String field)throws IOException {
        if(text.isEmpty()||!text.chars().allMatch(c->c>='0'&&c<='9'))throw new IOException("Invalid original nonnegative integer in "+field);
        try{return Long.parseLong(text);}catch(NumberFormatException failure){throw new IOException("Original integer capacity exceeded in "+field,failure);}
    }
    private static long positive(String text,String field)throws IOException {long value=nonnegative(text,field);if(value==0)throw new IOException("Positive original coordinate required");return value;}
    private static void finiteQuality(String text)throws IOException {
        if(!text.matches("[+-]?(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[eE][+-]?[0-9]+)?"))throw new IOException("Invalid original decimal QUAL");
        try{var decimal=new java.math.BigDecimal(text);double value=decimal.doubleValue();if(!Double.isFinite(value)||decimal.signum()<0)throw new IOException("Nonfinite/negative original QUAL");}
        catch(NumberFormatException failure){throw new IOException("Invalid original QUAL",failure);}
    }
    private static void increment(Map<String,Long> values,String key)throws IOException {values.put(key,add(values.getOrDefault(key,0L),1));}
    private static long add(long a,long b)throws IOException {try{return Math.addExact(a,b);}catch(ArithmeticException failure){throw new IOException("Complete source count capacity exceeded",failure);}}
    private static void interrupted()throws IOException {if(Thread.currentThread().isInterrupted())throw new IOException("Native capture validation interrupted; no completed result");}
    private static MessageDigest digest(){try{return MessageDigest.getInstance("SHA-256");}catch(java.security.NoSuchAlgorithmException failure){throw new AssertionError(failure);}}
}
