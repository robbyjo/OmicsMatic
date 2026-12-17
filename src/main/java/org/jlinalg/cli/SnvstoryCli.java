/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.stream.JsonReader;
import java.io.*;
import java.nio.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.security.*;
import java.util.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;

/** SNVstory inference for human germline VCFs. Only numeric ranges of pinned models are read. */
final class SnvstoryCli {
    private SnvstoryCli() {}
    private static final String HELP = """
            snvstory references --build 37|38 --models continental|gnomad|all --out NEW
            snvstory predict --input GERMLINE.vcf[.gz] --resources DIR|- --build 37|38
              --models continental|gnomad|all [--sample ID] [--xgb-input int64|int32] --out NEW
              continental runs the three R006 continental models. all adds seven regional
              models. gnomad runs only the three XGBoost models. Use b37 or hg38 names.
              Use the upstream resource_dir or stream bytes in references.tsv order on stdin.
              Default int64 models the Linux container. int32 replays the Windows byte copy.
              Outputs are population model scores. They are not individual ancestry fractions.
              SKIP3 restore missing files. FAIL2 check assembly, genotype fields and hashes.
              See docs/literature/snvstory.md for interpretation and memory requirements.""";

    private record Blob(String name, long size, String sha) {}
    private record Layout(int gamma, int start, int rows, int counts, int dual, int intercept, int a, int b) {}
    private record Panel(String id, Blob order, Blob model, Layout layout, List<String> labels) {}
    private static final String ROOT = "https://igm-public-dropbox.s3.amazonaws.com/snvstory/resource_dir/";
    // Model-specific byte offsets and feature order pinned to the public resource set.
    // Counts and coefficients are relative to the end of the dense support-vector block.
    private static final Blob KG37 = new Blob("genome_ver_converters/b37tohg38/b37.liftover_to_hg38.1kGP.nygc.json",11320676L,"4cfce66dc26d827babb35fb19342e4ee8b9a5a7437fbff1da5f8d4ca36ce3b66");
    private static final Blob SG37 = new Blob("genome_ver_converters/b37tohg38/b37_liftover_to_hg38.SGDP.json",3941743L,"69b47d4fc15dacbd34a76aa19c85b33d3a8b9c950d886166b34d236190b92b3a");
    private static final Blob HG38 = new Blob("genome_ver_converters/hg38tob37/hg38_liftoverAIMs.json",3308233L,"66afb07a3765d75964b0cef92cd6f6de5e5f5c24179e7f4d250eef8d6e236e68");
    private static final Blob ORDER_0 = new Blob("continental/matrix_attributes/77402_ordered_snps.txt",1225026L,"597f33469bfb7238a96cb8083ace4b7a0c72f0050b669b18ed985aad8c4b1853");
    private static final Blob ORDER_1 = new Blob("1k_genomes/wes_v2/continental/matrix_attributes/1kGP_wes_df.var_ids.txt",5295268L,"141190a03585da5abed5f3bca494118d240029d218c0b89bbf8db51cccacb444");
    private static final Blob ORDER_2 = new Blob("sgdp/continental/matrix_attributes/ordered_sgdp.intersect_exome.sparse_matrix.var_ids.txt",1845907L,"eda3b0baae3c2cb319bcead9499e4a521d0a82578cca381109c205052f90efc0");
    private static final Blob ORDER_3 = new Blob("subcontinental/eur/matrix_attributes/54795_ordered_snps.txt",867316L,"1e716c908c78e7bf6cc8f20f2fcb6a37c58b2bcac31908ed70845bfdc0ec8cdf");
    private static final Blob ORDER_4 = new Blob("subcontinental/eas/matrix_attributes/11897_ordered_snps.txt",188509L,"88fa15d91fb2e9b5d42e89f7fd0f62e510f62fa89e5939d2ba4d956c644e5f4a");
    private static final List<Panel> PANELS = List.of(
            new Panel("gnomAD_continental", ORDER_0,
                    new Blob("continental/machine_learning_models/xgb_model_7.50E-49.bin",215721L,"7008113915882b1a98588ac4a8073706077bf8dc927408d4e06f1df8fbc41514"),
                    null, List.of("afr", "amr", "asj", "eas", "eur", "sas")),
            new Panel("1kGP_continental", ORDER_1,
                    new Blob("1k_genomes/wes_v2/continental/machine_learning_models/svm_3.333333_continental.p",3271976423L,"6610703342d0737f0f955e148b268549c2c9d860382bddff843c068aa53c0419"),
                    new Layout(681,6647,1455,52,121,46724,46843,46962), List.of("eur", "eas", "amr", "sas", "afr")),
            new Panel("SGDP_continental", ORDER_2,
                    new Blob("sgdp/continental/machine_learning_models/model_continental_c2.8222222222222224.p",214821203L,"c25dc0b29d25e43c5ff42b5b702b578801a054a2795411d3a5e6521baf177847"),
                    new Layout(713,1955,274,52,129,13324,13531,13738), List.of("Africa", "America", "EastAsia", "Oceania", "WestEurasia", "CentralAsiaSiberia", "SouthAsia")),
            new Panel("gnomAD_eur", ORDER_3,
                    new Blob("subcontinental/eur/machine_learning_models/xgb_model_1.78E-24.bin",283265L,"15bd0cbdf874f8188a8a376ee3923c1361183b68f6ec1fa6617b376e7c86f296"),
                    null, List.of("fin", "nfe_bgr", "nfe_est", "nfe_nwe", "nfe_onf", "nfe_seu", "nfe_swe")),
            new Panel("gnomAD_eas", ORDER_4,
                    new Blob("subcontinental/eas/machine_learning_models/xgb_model_1.78E-09.bin",120945L,"e8d04d9f5822cec690700ef4dcdbd5357a8f1b9accbde3f99972d7867ae0a981"),
                    null, List.of("eas_jpn", "eas_kor", "eas_oea")),
            new Panel("1kGP_afr", ORDER_1,
                    new Blob("1k_genomes/wes_v2/afr/machine_learning_models/svm_5.0_afr.p",1405499415L,"1437fed19776ccf9f59e3f171d4b365d4bd3add9b4ae6aa0b4a2b11dc7f8e095"),
                    new Layout(713,3359,625,52,129,30172,30379,30586), List.of("African Caribbean in Barbados", "Gambian in Western Division, The Gambia", "Esan in Nigeria", "Mende in Sierra Leone", "Yoruba in Ibadan, Nigeria", "Luhya in Webuye, Kenya", "African Ancestry in Southwest US")),
            new Panel("1kGP_amr", ORDER_1,
                    new Blob("1k_genomes/wes_v2/amr/machine_learning_models/svm_4.666666666666666_amr.p",748842451L,"d75e440f54adcc0811b2354757cd3acd5d9308e76ac9c3673ac56106ce77d6d6"),
                    new Layout(665,2143,333,52,117,8152,8239,8326), List.of("Puerto Rican in Puerto Rico", "Colombian in Medellin, Colombia", "Peruvian in Lima, Peru", "Mexican Ancestry in Los Angeles, California")),
            new Panel("1kGP_eas", ORDER_1,
                    new Blob("1k_genomes/wes_v2/eas/machine_learning_models/svm_2.277777777777778_eas.p",1115396403L,"acaea0b05230c70018811c58ea02a9b6d9386d93b9a6fd2874e8d79f4b576e32"),
                    new Layout(681,2811,496,52,121,16036,16155,16274), List.of("Southern Han Chinese, China", "Chinese Dai in Xishuangbanna, China", "Kinh in Ho Chi Minh City, Vietnam", "Han Chinese in Bejing, China", "Japanese in Tokyo, Japan")),
            new Panel("1kGP_eur", ORDER_1,
                    new Blob("1k_genomes/wes_v2/eur/machine_learning_models/svm_4.0_eur.p",897261403L,"d8a4ccd020b7f6fb29f295b6ce8a36e4b6ac7e32c3160e48dcc3680dd651a070"),
                    new Layout(665,2407,399,52,117,9736,9823,9910), List.of("British in England and Scotland", "Finnish in Finland", "Iberian populations in Spain", "Toscani in Italy")),
            new Panel("1kGP_sas", ORDER_1,
                    new Blob("1k_genomes/wes_v2/sas/machine_learning_models/svm_2.8222222222222224_sas.p",1068172023L,"5196be7a037c1d03e37205c1a1774eea3306585a57bbe1498e2cb961676e6acd"),
                    new Layout(681,2727,475,52,121,15364,15483,15602), List.of("Punjabi in Lahore,Pakistan", "Bengali in Bangladesh", "Sri Lankan Tamil in the UK", "Indian Telugu in the UK", "Gujarati Indian in Houston,TX")));

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("--help")) {
            out.println(HELP);
            return 0;
        }
        try {
            boolean score = args[0].equals("predict");
            if (!score && !args[0].equals("references")) throw new IOException("Choose predict or references");
            var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length), score ?
                    Set.of("input","resources","sample","xgb-input","models","build","out") : Set.of("models","build","out"));
            return VariantScoreAnalysis.execute("snvstory", args[0], opts, out, err,
                    (dir, meta, warn) -> execute(score, opts, dir, meta, warn));
        } catch (Exception e) {
            err.println("FAIL2. " + e.getMessage() + ". See snvstory --help.");
            return 2;
        }
    }

    private static void execute(boolean predict, Map<String,String> opts, Path dir, Map<String,Object> meta,
                                List<String> warnings) throws Exception {
        String build = FollowupSupport.required(opts,"build");
        String profile = FollowupSupport.required(opts,"models");
        if (!Set.of("37","38").contains(build)) throw new IOException("Choose build 37 or 38");
        List<Panel> panels = switch (profile) {
            case "all" -> PANELS;
            case "continental" -> PANELS.stream().filter(p -> p.id.endsWith("_continental")).toList();
            case "gnomad" -> PANELS.stream().filter(p -> p.id.startsWith("gnomAD")).toList();
            default -> throw new IOException("Choose continental, gnomad or all");
        };
        meta.put("build",build);
        meta.put("models",profile);
        meta.put("snvstory_reference_commit","10cbd69b4a316f5d964533ae5bdcc80b13c84759");
        var refs = new LinkedHashSet<Blob>();
        for (Panel p : panels) {
            Blob converter = conversion(p,build);
            if (converter!=null) refs.add(converter);
            refs.add(p.order);
            refs.add(p.model);
        }
        try (var w = Files.newBufferedWriter(dir.resolve("references.tsv"))) {
            w.write("path\tbytes\tsha256\turl\n");
            for (var b : refs) w.write(b.name+"\t"+b.size+"\t"+b.sha+"\t"+ROOT+b.name+"\n");
        }
        if (!predict) return;
        Pin vcf = input(opts,"input");
        String dtype=opts.getOrDefault("xgb-input","int64");
        if (!Set.of("int64","int32").contains(dtype)) throw new IOException("Choose int64 or int32 for --xgb-input");
        meta.put("xgb_input",dtype);
        boolean int32=dtype.equals("int32");
        if (int32) warnings.add("Replaying XGBoost 1.0.2 int32 byte copying. Values are reinterpreted as float bits. "
                + "Keep these diagnostics separate from the int64 Linux profile.");
        var source = new Resources(FollowupSupport.required(opts,"resources"));
        meta.put("input_sha256",vcf.sha256());
        var samples = sampleNames(vcf.path(), opts.get("sample"));
        meta.put("samples",samples.size());
        var predictions = new LinkedHashMap<String,double[][]>();
        var maps = new HashMap<Blob,Map<String,String>>();
        var genotypes = new HashMap<Blob,Matrix>();
        for (var p : panels) {
            var converter = conversion(p,build);
            if (converter!=null && !maps.containsKey(converter))
                maps.put(converter,source.read(converter,SnvstoryCli::mapping));
            if (!genotypes.containsKey(p.order)) {
                var index = source.read(p.order,SnvstoryCli::index);
                Matrix g = genotypes(vcf.path(),samples,index,maps.getOrDefault(converter,Map.of()));
                if (g.matched==0) throw new IOException("No matching loci for " + p.id + ". Check assembly and chromosome prefix");
                genotypes.put(p.order,g);
                if (g.repeated>0) warnings.add(p.id+" has "+g.repeated+" repeated loci. The last genotype at a locus wins.");
                if (g.partial>0) warnings.add(p.id+" has "+g.partial+" partial genotypes encoded as one by SNVstory.");
                if (Arrays.stream(g.nonzero).anyMatch(x->x==0))
                    warnings.add(p.id+" includes all-zero model input. Do not interpret the scores for those samples.");
            }
            Matrix g = genotypes.get(p.order);
            predictions.put(p.id,source.read(p.model,in -> p.layout==null ? trees(in,g,p,int32) : svm(in,g,p)));
        }
        source.finish();
        vcf.check();
        write(dir,panels,samples,predictions,genotypes);
        warnings.add("Research use only. Scores depend on reference sampling and genotype coverage. "
                + "Do not interpret them as fractions of genetic ancestry, race or clinical eligibility.");
    }

    private static Blob conversion(Panel p, String build) {
        if (p.id.startsWith("gnomAD")) return build.equals("38") ? HG38 : null;
        if (build.equals("38")) return null;
        return p.id.startsWith("1kGP") ? KG37 : SG37;
    }

    @FunctionalInterface
    private interface Decode<T> { T parse(InputStream in) throws Exception; }

    private static final class Resources {
        final Path local;
        Resources(String path) { local=path.equals("-") ? null : Path.of(path); }

        <T> T read(Blob file, Decode<T> decoder) throws Exception {
            if (local!=null) {
                Path path=local.resolve(file.name);
                if (!Files.isRegularFile(path)) throw new VariantScoreAnalysis.Unavailable(
                        "Restore " + file.name + " using snvstory references and set --resources to resource_dir");
                if (Files.size(path)!=file.size) throw new IOException("Restore exact file size for "+file.name);
                try (var in=new BufferedInputStream(Files.newInputStream(path))) {
                    return decode(in,file,decoder);
                }
            }
            return decode(System.in,file,decoder);
        }

        private <T> T decode(InputStream raw, Blob file, Decode<T> decoder) throws Exception {
            var md=MessageDigest.getInstance("SHA-256");
            var input=new DigestInputStream(raw,md);
            if (file.name.endsWith(".p")) {
                // The fixed ranges in Layout consume exactly one model. No object deserializer.
                T result=decoder.parse(input);
                check(file,md);
                return result;
            }
            byte[] payload=readBytes(input,Math.toIntExact(file.size));
            check(file,md);
            return decoder.parse(new ByteArrayInputStream(payload));
        }

        private void check(Blob file, MessageDigest md) throws IOException {
            if (!HexFormat.of().formatHex(md.digest()).equals(file.sha))
                throw new IOException("SHA-256 mismatch for "+file.name+". Check resource version and stream order");
        }

        void finish() throws IOException {
            if (local==null && System.in.read()!=-1) throw new IOException("Extra reference bytes after last model");
        }
    }

    private static byte[] readBytes(InputStream in, int n) throws IOException {
        byte[] buf = new byte[n];
        if (in.readNBytes(buf,0,n)!=n) throw new EOFException("Incomplete reference stream. Restore references in listed order");
        return buf;
    }

    private static BufferedReader text(InputStream in) {
        return new BufferedReader(new InputStreamReader(in,StandardCharsets.UTF_8));
    }

    private static Map<String,String> mapping(InputStream in) throws IOException {
        Map<String,String> map = new HashMap<>();
        var r=new JsonReader(text(in));
        r.beginObject();
        while (r.hasNext()) map.put(r.nextName(),r.nextString());
        r.endObject();
        return map;
    }

    private static Map<String,Integer> index(InputStream in) throws IOException {
        Map<String,Integer> order=new HashMap<>();
        var r=text(in);
        for (String line; (line=r.readLine())!=null;)
            if (order.put(line.strip(),order.size())!=null) throw new IOException("Duplicate model locus");
        return order;
    }

    record Sample(String id, int column) {}
    private static List<Sample> sampleNames(Path path,String requested) throws IOException {
        try (var r=FollowupSupport.textReader(path)) {
            for (String line; (line=r.readLine())!=null;) {
                if (line.startsWith("##")) continue;
                if (!line.startsWith("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t")) break;
                String[] header=line.split("\t",-1);
                var ids=new HashSet<String>();
                var list=new ArrayList<Sample>();
                for (int i=9; i<header.length; i++) {
                    if (header[i].isBlank() || !ids.add(header[i])) throw new IOException("Need unique nonempty sample IDs");
                    if (requested==null || header[i].equals(requested)) list.add(new Sample(header[i],i));
                }
                if (list.isEmpty()) throw new IOException("No matching sample in VCF");
                return list;
            }
        }
        throw new IOException("Supply a germline VCF with #CHROM header and sample columns");
    }

    record Matrix(byte[][] dosage, int matched, int repeated, int partial, int[] nonzero) {}
    static byte genotype(String field) throws IOException {
        int n=field.indexOf(':');
        if ((n<0 ? field.length() : n)!=3 || field.charAt(1)!='/' && field.charAt(1)!='|')
            throw new IOException("Use diploid GT first with single-digit allele indices at model loci");
        char a=field.charAt(0), b=field.charAt(2);
        if (".0123456789".indexOf(a)<0 || ".0123456789".indexOf(b)<0)
            throw new IOException("Invalid allele at model locus");
        if (a!=b) return 1;
        return (byte)(a=='0'||a=='.' ? 0 : 2);
    }

    static Matrix genotypes(Path path,List<Sample> samples,Map<String,Integer> index,
                            Map<String,String> converter) throws IOException {
        var seen=new BitSet(index.size());
        int repeated=0, partial=0, n=0;
        byte[][] dosage=new byte[samples.size()][index.size()];
        int[] nonzero=new int[samples.size()];
        try (var r=FollowupSupport.textReader(path)) {
            for (String line; (line=r.readLine())!=null;) {
                if (line.startsWith("##")) continue;
                String[] v=line.split("\t",-1);
                if (line.startsWith("#CHROM\t")) {
                    if (n!=0) throw new IOException("Repeated #CHROM header. Supply one VCF with consistent sample columns");
                    n=v.length;
                    for (Sample s : samples) {
                        if (s.column>=n || !v[s.column].equals(s.id))
                            throw new IOException("VCF sample columns changed. Keep the same input throughout the run");
                    }
                    continue;
                }
                if (n<10 || v.length!=n) throw new IOException("Inconsistent VCF columns");
                String key=v[0]+"_"+v[1]+"_"+v[3]+"_"+v[4];
                Integer j=index.get(converter.getOrDefault(key,key));
                if (j==null) continue;
                if (!v[8].equals("GT") && !v[8].startsWith("GT:")) throw new IOException("GT must be first at model loci");
                if (seen.get(j)) repeated++;
                seen.set(j);
                for (int i=0;i<samples.size();i++) {
                    String cell=v[samples.get(i).column];
                    byte gt=genotype(cell);
                    if (gt==1 && (cell.charAt(0)=='.'||cell.charAt(2)=='.')) partial++;
                    if (dosage[i][j]!=0) nonzero[i]--;
                    dosage[i][j]=gt;
                    if (gt!=0) nonzero[i]++;
                }
            }
        }
        return new Matrix(dosage,seen.cardinality(),repeated,partial,nonzero);
    }

    private static ByteBuffer le(byte[] bytes) { return ByteBuffer.wrap(bytes).order(ByteOrder.LITTLE_ENDIAN); }

    // XGBoost 1.0 binary gbtree. The pinned models store 100 rounds in class order.
    private static double[][] trees(InputStream in,Matrix matrix,Panel p,boolean int32) throws IOException {
        ByteBuffer b=le(in.readAllBytes());
        int classes=p.labels.size(), n=b.getInt(172);
        if (b.getInt(4)!=matrix.dosage[0].length || b.getInt(8)!=classes || n!=100*classes)
            throw new IOException("Check XGBoost model dimensions");
        float[][] sums=new float[matrix.dosage.length][classes];
        for (float[] s:sums) Arrays.fill(s,b.getFloat(0));
        int start=332;
        for (int i=0;i<n;i++) {
            int count=b.getInt(start+4);
            for (int r=0;r<sums.length;r++) {
                int node=0;
                for (int depth=0; ;depth++) {
                    if (node<0||node>=count||depth>=count) throw new IOException("Invalid tree");
                    int pos=start+148+20*node;
                    int left=b.getInt(pos+4),split=b.getInt(pos+12);
                    float value=b.getFloat(pos+16);
                    if (left==-1) { sums[r][i%classes]+=value; break; }
                    byte gt=matrix.dosage[r][split & Integer.MAX_VALUE];
                    // A zero disappears in the upstream CSR matrix.
                    // XGBoost 1.0.2 c_array copies equal-width int32 bytes directly into float slots.
                    float input=int32 ? Float.intBitsToFloat(gt) : gt;
                    node=(gt==0 ? split<0 : input<value) ? left : b.getInt(pos+8);
                }
            }
            start+=148+36*count;
        }
        for (int i=0;i<n;i++)
            if (b.getInt(start+4*i)!=i%classes) throw new IOException("Unexpected tree order");
        double[][] result=new double[sums.length][classes];
        for (int r=0;r<result.length;r++) {
            float max=Float.NEGATIVE_INFINITY;
            for (float x:sums[r]) max=Math.max(max,x);
            double z=0;
            for (int j=0;j<classes;j++) {
                result[r][j]=(float)Math.exp(sums[r][j]-max);
                z+=result[r][j];
            }
            for (int j=0;j<classes;j++) result[r][j]=(float)result[r][j]/(float)z;
        }
        return result;
    }

    private static double[] values(ByteBuffer b,int pos,int n) {
        var result=new double[n];
        b.position(pos).asDoubleBuffer().get(result);
        return result;
    }

    // Read a single dense support vector at a time. Offsets and dimensions come
    // from the pinned release, never from instructions in the serialized file.
    private static double[][] svm(InputStream in,Matrix matrix,Panel p) throws IOException {
        Layout layout=p.layout;
        int k=p.labels.size(), pairs=k*(k-1)/2, count=matrix.dosage.length, features=matrix.dosage[0].length;
        ByteBuffer header=le(readBytes(in,layout.start));
        double gamma=header.getDouble(layout.gamma);
        int width=8*features;
        long svSize=(long)width*layout.rows;
        if (!(gamma>0) || Integer.toUnsignedLong(header.getInt(layout.start-4))!=svSize)
            throw new IOException("Incompatible support-vector block");
        double[][] kernels=new double[count][layout.rows];
        int[][] sparse=new int[count][];
        double[] norms=new double[count];
        for (int i=0;i<count;i++) {
            byte[] x=matrix.dosage[i];
            sparse[i]=new int[matrix.nonzero[i]];
            int j=0;
            for (int c=0;c<features;c++) if (x[c]!=0) {
                sparse[i][j++]=c;
                norms[i]+=x[c]*x[c];
            }
        }
        byte[] bytes=new byte[width];
        DoubleBuffer row=le(bytes).asDoubleBuffer();
        double[] sv=new double[features];
        for (int r=0;r<layout.rows;r++) {
            if (in.readNBytes(bytes,0,width)!=width) throw new EOFException("Truncated support-vector block");
            row.rewind().get(sv);
            double sum=0;
            for (double x:sv) sum+=x*x;
            for (int i=0;i<count;i++) {
                double dot=0;
                byte[] x=matrix.dosage[i];
                for (int c:sparse[i]) dot+=x[c]*sv[c];
                kernels[i][r]=Math.exp(-gamma*Math.max(0,sum+norms[i]-2*dot));
            }
        }
        ByteBuffer tail=le(readBytes(in,Math.toIntExact(p.model.size-layout.start-svSize)));
        int[] counts=new int[k];
        tail.position(layout.counts).asIntBuffer().get(counts);
        double[] dual=values(tail,layout.dual,(k-1)*layout.rows);
        double[] intercept=values(tail,layout.intercept,pairs);
        double[] a=values(tail,layout.a,pairs), b=values(tail,layout.b,pairs);
        double[][] result=new double[count][];
        for (int i=0;i<count;i++) result[i]=SnvSvm.predict(kernels[i],counts,dual,intercept,a,b);
        return result;
    }

    private static void write(Path dir,List<Panel> panels,List<Sample> samples,Map<String,double[][]> scores,
                              Map<Blob,Matrix> genotypes) throws IOException {
        try (var probs=Files.newBufferedWriter(dir.resolve("probabilities.tsv"));
             var calls=Files.newBufferedWriter(dir.resolve("calls.tsv"))) {
            probs.write("sample\tmodel\tlabel\tprobability\tweighted_probability\n");
            calls.write("sample\tmodel\tlabel\tprobability\tfeatures\tmatched\tnonzero\n");
            for (int i=0;i<samples.size();i++) {
                for (Panel panel:panels) {
                    String prefix=samples.get(i).id+"\t"+panel.id+"\t";
                    double[] y=scores.get(panel.id)[i];
                    double weight=1;
                    if (!panel.id.endsWith("_continental")) {
                        String[] names=panel.id.split("_");
                        String parent=names[0]+"_continental";
                        Panel continent=panels.stream().filter(q->q.id.equals(parent)).findFirst().orElseThrow();
                        weight=scores.get(parent)[i][continent.labels.indexOf(names[1])];
                    }
                    int best=0;
                    double sum=0;
                    for (int c=0;c<y.length;c++) {
                        if (!Double.isFinite(y[c]) || y[c]<0 || y[c]>1) throw new IOException("Invalid probability");
                        sum+=y[c];
                        if (y[c]>y[best]) best=c;
                        probs.write(prefix+panel.labels.get(c)+"\t"+y[c]+"\t"+weight*y[c]+"\n");
                    }
                    if (Math.abs(sum-1)>1e-5) throw new IOException("Unnormalized probabilities");
                    Matrix g=genotypes.get(panel.order);
                    calls.write(prefix+panel.labels.get(best)+"\t"+y[best]+"\t"+g.dosage[i].length+"\t"+
                            g.matched+"\t"+g.nonzero[i]+"\n");
                }
            }
        }
    }
}
