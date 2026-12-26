/* SPDX-License-Identifier: GPL-3.0-or-later */
import io.jhdf.HdfFile;
import java.nio.file.*;
import java.io.*;
import java.util.*;
import org.broadinstitute.hellbender.utils.SimpleInterval;
import htsjdk.samtools.*;
import htsjdk.samtools.util.BufferedLineReader;
import org.apache.commons.math3.linear.*;
import org.broadinstitute.hellbender.tools.copynumber.formats.collections.*;
import org.broadinstitute.hellbender.tools.copynumber.formats.records.*;
import org.broadinstitute.hellbender.tools.copynumber.formats.metadata.*;
import org.broadinstitute.hellbender.tools.copynumber.denoising.*;
import org.broadinstitute.hellbender.tools.copynumber.formats.records.annotation.CopyNumberAnnotations;
/** GATK 4.7.0.0 comparison on the five pinned upstream fixtures. JHDF replaces only native HDF5 reading.
 * Run verify_denoise.py on the inputs first. The panel reader here handles the single-chunk fixtures only.
 */
public class GatkOracle {
    static void require(boolean cond,String context) {
        if (!cond) throw new IllegalStateException(context);
    }
    static Object read(HdfFile file, String key) {
        return file.getDatasetByPath(key).getData();
    }
    static String string(HdfFile file, String key) {
        var value=(String[])read(file,key);
        require(value.length==1,key);
        return value[0];
    }
    static double[] vec(HdfFile file, String key) {
        return (double[])read(file,key);
    }
    static double[][] matrix(HdfFile file, String key) {
        return (double[][])read(file,key);
    }
    static int whole(double v) {require((int)v==v,"int");return (int)v;}
    static List<SimpleInterval> targets(HdfFile file, String prefix) {
        var names=(String[])read(file,prefix+"/intervals/indexed_contig_names");
        var t=matrix(file,prefix+"/intervals/transposed_index_start_end");
        require(t.length==3 && t[0].length==t[1].length && t[1].length==t[2].length,"target dimensions");
        var result=new ArrayList<SimpleInterval>();
        for(int i=0;i<t[0].length;i++)
            result.add(new SimpleInterval(names[whole(t[0][i])],whole(t[1][i]),whole(t[2][i])));
        return result;
    }
    static SAMSequenceDictionary dict(HdfFile file,String key) {
        return new SAMTextHeaderCodec().decode(BufferedLineReader.fromString(string(file,key)), "fixture").getSequenceDictionary();
    }
    static double[][] chunk(HdfFile file,String prefix) {
        var m=matrix(file,prefix+"/chunk_0");
        require(vec(file,prefix+"/num_chunks")[0]==1 && vec(file,prefix+"/num_rows")[0]==m.length &&
                vec(file,prefix+"/num_columns")[0]==m[0].length,"matrix dimensions");
        return m;
    }
    static SimpleCountCollection sampleFromH5(Path path) {
        try(var h=new HdfFile(path)) {
            var meta=new SimpleSampleLocatableMetadata(string(h,"/sample_metadata/sample_name"),
                    dict(h,"/locatable_metadata/sequence_dictionary"));
            var x=targets(h,"");
            var y=matrix(h,"/counts/values");
            require(y.length==1 && y[0].length==x.size(),"HDF5 sample dimensions");
            var rows=new ArrayList<SimpleCount>();
            for(int i=0;i<x.size();i++) rows.add(new SimpleCount(x.get(i),whole(y[0][i])));
            return new SimpleCountCollection(meta,rows);
        }
    }
    static class Panel implements SVDReadCountPanelOfNormals {
        final double version;
        final double[][] raw,eigen;
        final double[] gc,medians,singular;
        final List<SimpleInterval> intervals,filtered;
        final SAMSequenceDictionary dictionary;
        Panel(Path path,boolean withGc) {
            try(var h=new HdfFile(path)) {
                version=vec(h,"/version/value")[0];
                dictionary=dict(h,"/sequence_dictionary/value");
                intervals=targets(h,"/original_data");
                filtered=targets(h,"/panel");
                raw=chunk(h,"/original_data/read_counts_samples_by_intervals");
                gc=withGc ? vec(h,"/original_data/interval_gc_content") : null;
                require(h.getChild("original_data") instanceof io.jhdf.api.Group g &&
                        g.getChildren().containsKey("interval_gc_content")==withGc,"PoN GC");
                medians=vec(h,"/panel/interval_fractional_medians");
                singular=vec(h,"/panel/singular_values");
                var t=chunk(h,"/panel/transposed_eigensamples_samples_by_intervals");
                eigen=new Array2DRowRealMatrix(t,false).transpose().getData();
                require(version==7 && singular.length==2 && t.length==2 && intervals.size()==94 &&
                    filtered.size()==85 && eigen.length==filtered.size() && medians.length==filtered.size() &&
                    intervals.containsAll(filtered),"panel dimensions");
            }
        }
        public double getVersion(){return version;}
        public int getNumEigensamples(){return singular.length;}
        public SAMSequenceDictionary getSequenceDictionary(){return dictionary;}
        public double[][] getOriginalReadCounts(){return new Array2DRowRealMatrix(raw,false).getData();}
        public List<SimpleInterval> getOriginalIntervals(){return List.copyOf(intervals);}
        public double[] getOriginalIntervalGCContent(){return gc==null?null:gc.clone();}
        public List<SimpleInterval> getPanelIntervals(){return List.copyOf(filtered);}
        public double[] getPanelIntervalFractionalMedians(){return medians.clone();}
        public double[] getSingularValues(){return singular.clone();}
        public double[][] getEigensampleVectors(){return new Array2DRowRealMatrix(eigen,false).getData();}
    }
    static SVDDenoisedCopyRatioResult apply(SimpleCountCollection counts, double[] gc, Panel panel, String mode) {
        if(panel==null) {
            RealMatrix standard=SVDDenoisingUtils.preprocessAndStandardizeSample(counts.getCounts(),
                   gc==null?null:gc.clone());
            return new SVDDenoisedCopyRatioResult(counts.getMetadata(),counts.getIntervals(),standard,standard);
        }
        int k=mode.equals("default") ? panel.getNumEigensamples() : Math.min(panel.getNumEigensamples(),Integer.parseInt(mode));
        return panel.denoise(counts,k);
    }
    public static void main(String[] args) throws Exception {
        if (args.length!=2) throw new IllegalArgumentException("GatkOracle INPUTS NEW_REFERENCE");
        Locale.setDefault(Locale.US);
        var dir=Path.of(args[0]);
        String stem="denoise-read-counts-wgs-read-counts-HCC1143_BL-n1-chr20-downsampled-deduplicated.";
        var counts=SimpleCountCollection.read(dir.resolve(stem+"tsv").toFile());
        var h5=sampleFromH5(dir.resolve(stem+"hdf5"));
        var annot=new AnnotatedIntervalCollection(dir.resolve("denoise-read-counts-wgs-annotated-intervals.tsv").toFile());
        var targets=counts.getIntervals();
        var dictionary=counts.getMetadata().getSequenceDictionary();
        double[] gc=annot.getRecords().stream().mapToDouble(a->a.getAnnotationMap().getValue(CopyNumberAnnotations.GC_CONTENT)).toArray();
        require(counts.size()==94 && counts.size()==h5.size(),"count rows");
        require(counts.getMetadata().getSampleName().equals(h5.getMetadata().getSampleName()),"sample");
        require(dictionary.equals(h5.getMetadata().getSequenceDictionary()) &&
                dictionary.equals(annot.getMetadata().getSequenceDictionary()),"dictionary");
        require(targets.equals(h5.getIntervals()) && targets.equals(annot.getIntervals()),"ordered intervals");
        require(Arrays.equals(counts.getCounts(),h5.getCounts()),"counts unequal");
        System.out.println("Matched 94 counts, ordered target intervals, sample and dictionary across formats.");
        var panels=Map.of("nogc",new Panel(dir.resolve("wgs-no-gc.pon.hdf5"),false),
                         "dogc",new Panel(dir.resolve("wgs-do-gc.pon.hdf5"),true));
        for(var panel:panels.values()) {
            require(dictionary.equals(panel.dictionary),"PoN dictionary");
            require(targets.equals(panel.intervals),"PoN original intervals");
            require(panel.gc==null || Arrays.equals(panel.gc,gc),"PoN GC values");
        }
        var answers=new LinkedHashMap<String,SVDDenoisedCopyRatioResult>();
        for(String format:List.of("tsv","hdf5"))
        for(String extra:List.of("plain","annot"))
        for(String label:List.of("none","nogc","dogc"))
        for(String mode:List.of("default","0","1","10")) {
            String name=String.join("_",format,extra,label,mode);
            var panel=panels.get(label);
            var ref=apply(format.equals("tsv")?counts:h5,extra.equals("annot")?gc:null,panel,mode);
            var expected=panel==null?targets:panel.filtered;
            for(var cr:List.of(ref.getStandardizedCopyRatios(),ref.getDenoisedCopyRatios())) {
                require(cr.getIntervals().equals(expected),"result intervals "+name);
                require(cr.getLog2CopyRatioValues().stream().allMatch(Double::isFinite),"finite results "+name);
            }
            answers.put(name,ref);
        }
        var output=Files.createDirectory(Path.of(args[1]));
        for(var entry:answers.entrySet()) {
            String name=entry.getKey();
            entry.getValue().write(output.resolve(name+".s.tsv").toFile(),output.resolve(name+".d.tsv").toFile());
            try (var file=Files.newBufferedWriter(output.resolve(name+".precision.txt"))) {
                for (var ratios : List.of(entry.getValue().getStandardizedCopyRatios(),entry.getValue().getDenoisedCopyRatios()))
                    for (double value : ratios.getLog2CopyRatioValues()) file.write(Double.toString(value)+"\n");
            }
            for(String suffix:List.of(".s.tsv",".d.tsv")) {
                var path=output.resolve(name+suffix);
                if(name.startsWith("hdf5_"))require(Files.mismatch(path,output.resolve(name.replace("hdf5_","tsv_")+suffix))==-1,"file mismatch "+name);
            }
        }
        System.out.println("Wrote "+answers.size()+" pairs, matching HDF5 and TSV results byte-for-byte.");
    }
}
