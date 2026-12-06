/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.sql.*;
import java.util.*;
import java.util.regex.*;
import java.util.zip.GZIPInputStream;

/** Reads released human variant effect scores, retaining the source's allele and assay labels. */
final class DeepRipeScores {
    private DeepRipeScores() { }
    static final Set<String> OPTIONS=Set.of("scores","variant-ids","strand","variants","region","rbp","model","min-variant-max-abs");
    private static final Pattern WIDE=Pattern.compile("^DeepRipe_(plus|minus)_(.+?)_(lip_hg2|clip_hg2|clip_k5|parclip)$");
    private static final Pattern PAPER=Pattern.compile("^([^_]+)_(\\d+)_(\\d+)_.+_([^_/]+)/([^_/]+)_([+-])$");
    private static final Pattern REGION=Pattern.compile("^(.+):(\\d+)-(\\d+)$");
    private static final String HEADER="id\tchrom\tpos\tsource_ref\tsource_alt\tallele_status\tstrand\trbp\tcell_line\tmodel\tsource_feature\tref_score\talt_score\tsigned_delta\tabs_delta\tscore_status\tassembly\tgenome_ref\tcohort\tsource_sheet\tsource_row\n";
    record Site(String id,String chrom,long pos,String ref,String alt,String status,String strand,
                String assembly,String genomeRef,String cohort,String sheet,String sourceRow) {
        Site(String id,String chrom,long pos,String ref,String alt,String status,String strand) {
            this(id,chrom,pos,ref,alt,status,strand,"","","","","");
        }
    }
    record Feature(String rbp,String cell,String model,String label,String strand) {}
    record Region(String chrom,long start,long end) {}
    record Key(String chrom,long pos,String ref,String alt) {}
    static Feature feature(String rbp,String family,String label,String strand) throws IOException {
        String cell=switch(family) {
            case "parclip" -> "HEK293";
            case "eclip_hg2" -> "HepG2";
            case "eclip_k5" -> "K562";
            default -> throw new IOException("Unknown model family "+family+". Use parclip, eclip_hg2 or eclip_k5.");
        };
        return new Feature(rbp,cell,family,label,strand);
    }
    static BufferedReader reader(Path path) throws IOException {
        InputStream raw=Files.newInputStream(path);
        try {
            if(path.getFileName().toString().endsWith(".gz")) raw=new GZIPInputStream(raw);
            return new BufferedReader(new InputStreamReader(raw,StandardCharsets.UTF_8));
        } catch(IOException e) {raw.close();throw e;}
    }
    static long position(String s) throws IOException {
        try {long n=Long.parseLong(s);if(n>0)return n;}catch(NumberFormatException ignored) { }
        throw new IOException("Invalid 1-based source position: "+s);
    }
    private static Region region(String text) throws IOException {
        if(text==null)return null;
        Matcher m=REGION.matcher(text);
        if(!m.matches())throw new IOException("Use --region CHROM:START-END (1-based inclusive)");
        long start=position(m.group(2)),end=position(m.group(3));
        if(start>end)throw new IOException("Region start exceeds end");
        return new Region(m.group(1),start,end);
    }
    private static String chromKey(String chrom) {return chrom.startsWith("chr")?chrom.substring(3):chrom;}
    static String truth(String a,String b) {
        return a.equalsIgnoreCase(b)?"source_ref_equals_alt":"source_alleles";
    }
    private static Set<Key> variantFilter(String arg) throws IOException {
        if(arg==null)return null;
        var result=new HashSet<Key>();
        try(BufferedReader in=reader(Path.of(arg))) {
            if(!"chrom\tpos\tref\talt".equals(in.readLine()))throw new IOException("--variants needs TSV header chrom, pos, ref, alt");
            for(String line;(line=in.readLine())!=null;) {
                String[] v=line.split("\t",-1);
                if(v.length!=4 || v[0].isEmpty() || v[2].isEmpty() || v[3].isEmpty())
                    throw new IOException("Incomplete allele key in --variants");
                result.add(new Key(chromKey(v[0]),position(v[1]),v[2],v[3]));
            }
        }
        return result;
    }
    static final class Output implements AutoCloseable {
        final BufferedWriter writer;
        final Region region;
        final Set<Key> keys;
        final String rbp,model;
        long sourceRows,rows,missing,encoded,sameAlleles;
        Output(Path file,Map<String,String> opts) throws IOException {
            region=region(opts.get("region"));
            keys=variantFilter(opts.get("variants"));
            rbp=opts.get("rbp");model=opts.get("model");
            if(model!=null)feature("",model,"","");
            writer=Files.newBufferedWriter(file,StandardCharsets.UTF_8);writer.write(HEADER);
        }
        boolean site(Site s) {
            sourceRows++;
            String chrom=chromKey(s.chrom());
            return (region==null || (chrom.equals(chromKey(region.chrom())) && s.pos()>=region.start() && s.pos()<=region.end()))
                    && (keys==null || keys.contains(new Key(chrom,s.pos(),s.ref(),s.alt())));
        }
        boolean want(Feature f) {return (rbp==null || rbp.equals(f.rbp())) && (model==null || model.equals(f.model()));}
        void write(Site s,Feature f,double ref,double alt,double delta) throws IOException {
            if(!want(f))return;
            if(Double.isInfinite(ref)||Double.isInfinite(alt)||Double.isInfinite(delta))throw new IOException("Infinite DeepRiPe score for "+s.id());
            rows++; if(Double.isNaN(delta))missing++;
            if(s.status().equals("encoded_indel"))encoded++;
            if(s.status().equals("source_ref_equals_alt"))sameAlleles++;
            String strand=f.strand().isEmpty()?s.strand():f.strand();
            String[] values={s.id(),s.chrom(),Long.toString(s.pos()),s.ref(),s.alt(),s.status(),strand,f.rbp(),f.cell(),f.model(),
                    f.label(),number(ref),number(alt),number(delta),number(Math.abs(delta)),Double.isNaN(delta)?"missing":"present",
                    s.assembly(),s.genomeRef(),s.cohort(),s.sheet(),s.sourceRow()};
            for(String value:values) if(value.indexOf('\t')>=0 || value.indexOf('\n')>=0 || value.indexOf('\r')>=0)
                throw new IOException("A source identifier contains a tab or newline");
            writer.write(String.join("\t",values));writer.newLine();
        }
        @Override public void close() throws IOException {writer.close();}
    }
    private static String number(double x) {return Double.isNaN(x)?"":Double.toString(x);}
    static double parseScore(String s) throws IOException {
        if(s==null || s.isBlank() || s.equals("NA") || s.equals("NaN") || s.equals("."))return Double.NaN;
        try {return Double.parseDouble(s);}catch(NumberFormatException e){throw new IOException("Invalid numeric score: "+s,e);}
    }
    static Map<String,Object> run(Map<String,String> opts,Path products) throws Exception {
        Path scores=Path.of(FollowupSupport.required(opts,"scores")).toAbsolutePath().normalize();
        if(!Files.isRegularFile(scores))throw new NoSuchFileException(scores.toString());
        String file=scores.getFileName().toString();boolean hdf=file.endsWith(".h5") || file.endsWith(".hdf5");
        if(!hdf && (opts.containsKey("variant-ids") || opts.containsKey("strand") || opts.containsKey("min-variant-max-abs")))
            throw new IOException("--variant-ids, --strand and --min-variant-max-abs apply to faatpipe HDF5 only");
        var result=new LinkedHashMap<String,Object>();
        var warnings=new ArrayList<String>();
        try(Output out=new Output(products.resolve("scores.tsv"),opts)) {
            String format=hdf?DeepRipeScoresHdf.read(scores,opts,out,warnings):readTable(scores,out);
            result.put("format",format);result.put("source_rows",out.sourceRows);result.put("score_rows",out.rows);
            result.put("missing_delta_rows",out.missing);result.put("encoded_indel_rows",out.encoded);
            result.put("same_source_allele_rows",out.sameAlleles);
            if(out.rows==0)warnings.add("No source scores matched the selected allele, region, RBP and model filters.");
            if(out.sameAlleles>0)warnings.add("Some source records report identical reference and alternate alleles. The supplied annotation values and allele labels are retained.");
            if(out.encoded>0)warnings.add("The source encodes insertions or deletions in the variant ID. Their literal nucleotide alleles are unavailable.");
            if(out.missing>0)warnings.add("Missing source scores remain empty in the numerical output.");
            if(format.equals("P238 published allele scores"))warnings.add("Alleles and probabilities follow the published row labels. They do not establish the reference genome allele.");
        }
        result.put("warnings",warnings);return result;
    }
    private static String readTable(Path p,Output out) throws Exception {
        String filename=p.getFileName().toString();
        boolean parquet=filename.endsWith(".parquet");
        boolean csv=filename.endsWith(".csv")||filename.endsWith(".csv.gz");
        if(!parquet && !csv && !(filename.endsWith(".tsv")||filename.endsWith(".tsv.gz")||filename.endsWith(".txt")||filename.endsWith(".txt.gz")))
            throw new IOException("Use original CSV, TSV, Parquet or HDF5 scores. Export a published worksheet as TSV for this operation.");
        String input=GtexParquet.literal(p.toString());
        String from=parquet?"read_parquet("+input+")":"read_csv("+input+", header=true, delim="+GtexParquet.literal(csv?",":"\t")+", all_varchar=true, parallel=false, sample_size=-1)";
        try(Connection con=GtexParquet.open();Statement st=con.createStatement()) {
            st.execute("SET threads=1");
            try(ResultSet rs=st.executeQuery("SELECT * FROM "+from)) {
                var cols=new LinkedHashMap<String,Integer>();var md=rs.getMetaData();
                for(int i=1;i<=md.getColumnCount();i++)cols.put(md.getColumnLabel(i),i);
                if(cols.keySet().containsAll(List.of("RBP","Model","Variant","Ref_score","Alt_Score"))) {
                    while(rs.next())readPaper(rs,out);
                    return "P238 published allele scores";
                }
                if(cols.keySet().containsAll(List.of("id","assembly","chromosome","position","strand","reported_allele1","reported_allele2",
                        "genome_ref","model","RBP","ref_score","alt_score","delta"))) {
                    while(rs.next()) {
                        Site site=new Site(rs.getString("id"),rs.getString("chromosome"),position(rs.getString("position")),
                                rs.getString("reported_allele1"),rs.getString("reported_allele2"),"source_labelled_alleles",rs.getString("strand"),
                                rs.getString("assembly"),rs.getString("genome_ref"),"","","");
                        Feature f=assay(rs.getString("RBP"),rs.getString("model"));
                        if(out.site(site) && out.want(f))
                            out.write(site,f,parseScore(rs.getString("ref_score")),parseScore(rs.getString("alt_score")),parseScore(rs.getString("delta")));
                    }
                    return "DeepRiPe original predictions";
                }
                if(cols.keySet().containsAll(List.of("cohort","source_sheet","source_row","variant","rbp","model","chromosome","start","end",
                        "first_reported_allele","second_reported_allele","strand","reported_ref_score","reported_alt_score","alt_minus_ref_score"))) {
                    while(rs.next()) {
                        if(!Objects.equals(rs.getString("start"),rs.getString("end")))
                            throw new IOException("Source study score covers more than one nucleotide");
                        Site site=new Site(rs.getString("variant"),rs.getString("chromosome"),position(rs.getString("start")),
                                rs.getString("first_reported_allele"),rs.getString("second_reported_allele"),"source_labelled_alleles",rs.getString("strand"),
                                "","",rs.getString("cohort"),rs.getString("source_sheet"),rs.getString("source_row"));
                        Feature f=assay(rs.getString("rbp"),rs.getString("model"));
                        if(out.site(site) && out.want(f))out.write(site,f,parseScore(rs.getString("reported_ref_score")),
                                parseScore(rs.getString("reported_alt_score")),parseScore(rs.getString("alt_minus_ref_score")));
                    }
                    return "P238 packaged study scores";
                }
                boolean raw=cols.keySet().containsAll(List.of("chr","pos","Uploaded_variant","ref","alt"));
                String chrom=raw?"chr":"chrom",id=raw?"Uploaded_variant":"id";
                if(!cols.keySet().containsAll(List.of(chrom,"pos",id,"ref","alt")))throw new IOException("Missing source variant identity columns");
                var features=new LinkedHashMap<Integer,Feature>();
                for(var col:cols.entrySet()) {
                    String name=col.getKey();Matcher m=WIDE.matcher(name);
                    if(m.matches()) {
                        String family=switch(m.group(3)){case "parclip" -> "parclip";case "clip_k5" -> "eclip_k5";default -> "eclip_hg2";};
                        features.put(col.getValue(),feature(m.group(2),family,name,m.group(1).equals("plus")?"+":"-"));
                    } else if(raw && !Set.of(chrom,"pos",id,"ref","alt").contains(name)) {
                        if(out.model==null)throw new IOException("Original unqualified RBP columns require --model parclip, eclip_hg2 or eclip_k5");
                        features.put(col.getValue(),feature(name,out.model,name,""));
                    }
                }
                if(features.isEmpty())throw new IOException("No recognized DeepRiPe source score columns");
                while(rs.next()) {
                    String ref=rs.getString("ref"),alt=rs.getString("alt");
                    if(ref==null || alt==null)throw new IOException("Missing source variant allele");
                    Site site=new Site(rs.getString(id),rs.getString(chrom),position(rs.getString("pos")),ref,alt,truth(ref,alt),"");
                    if(out.site(site)) for(var f:features.entrySet())
                        if(out.want(f.getValue()))out.write(site,f.getValue(),Double.NaN,Double.NaN,parseScore(rs.getString(f.getKey())));
                }
                return raw?"DeepRVAT original wide RBP table":"DeepRVAT annotated wide table";
            }
        }
    }
    private static Feature assay(String rbp,String model) throws IOException {
        if(rbp==null || model==null)throw new IOException("Missing source RBP or assay identity");
        String family=model.toLowerCase(Locale.ROOT);
        if(family.contains("hepg2"))family="eclip_hg2";
        else if(family.contains("k562"))family="eclip_k5";
        else if(family.contains("parclip")||family.contains("par-clip"))family="parclip";
        else throw new IOException("Unrecognized published model: "+model);
        return feature(rbp,family,model,"");
    }
    private static void readPaper(ResultSet rs,Output out) throws Exception {
        String id=rs.getString("Variant"),model=rs.getString("Model"),rbp=rs.getString("RBP");
        if(id==null || rbp==null || model==null)throw new IOException("Incomplete published variant, RBP or model identity");
        Matcher m=PAPER.matcher(id);
        if(!m.matches() || !m.group(2).equals(m.group(3)))throw new IOException("Unsupported published SNP locus: "+id);
        Site site=new Site(id,m.group(1),position(m.group(2)),m.group(4),m.group(5),"source_labelled_alleles",m.group(6));
        Feature f=assay(rbp,model);
        if(out.site(site) && out.want(f)){
            double ref=parseScore(rs.getString("Ref_score")),alt=parseScore(rs.getString("Alt_Score"));
            out.write(site,f,ref,alt,alt-ref);
        }
    }
}
