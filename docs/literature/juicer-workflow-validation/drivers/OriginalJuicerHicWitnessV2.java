import java.io.*;
import java.lang.reflect.Field;
import java.nio.charset.StandardCharsets;
import java.util.*;
import juicebox.HiC;
import juicebox.data.*;
import juicebox.windowui.*;
import juicebox.tools.utils.original.Preprocessor;
import org.broad.igv.feature.Chromosome;
import htsjdk.tribble.util.LittleEndianInputStream;

/** Complete reference dump using the unmodified official 1.19.02 reader API.
 * No source implementation is patched; no matrix, block or indexed vector is sampled.
 */
public final class OriginalJuicerHicWitnessV2 {
    static long records, zooms, matrices, expectedValues, normalizationValues, unavailableApiVectors;
    private OriginalJuicerHicWitnessV2() { }
    static Object field(Object object, String name) throws Exception {
        Field field = object.getClass().getDeclaredField(name); field.setAccessible(true); return field.get(object);
    }
    static void string(DataOutputStream output, String text) throws IOException {
        byte[] bytes = text.getBytes(StandardCharsets.UTF_8); output.writeInt(bytes.length); output.write(bytes);
    }
    static TreeMap<String,Object> stringMap(Object value) throws IOException {
        if (!(value instanceof Map<?,?>)) throw new IOException("Expected original map");
        TreeMap<String,Object> result = new TreeMap<String,Object>();
        for (Map.Entry<?,?> entry : ((Map<?,?>)value).entrySet()) {
            if (!(entry.getKey() instanceof String)) throw new IOException("Original map key is not a string");
            result.put((String)entry.getKey(), entry.getValue());
        } return result;
    }
    static List<MatrixZoomData> zoomList(Matrix matrix) throws Exception {
        List<MatrixZoomData> result = new ArrayList<MatrixZoomData>();
        for (String name : new String[]{"bpZoomData","fragZoomData"}) {
            Object value = field(matrix, name);
            if (value == null) continue;
            if (!(value instanceof List<?>)) throw new IOException("Original zoom list type differs");
            for (Object item : (List<?>)value) result.add((MatrixZoomData)item);
        }
        Collections.sort(result, Comparator.comparing((MatrixZoomData z) -> z.getZoom().getUnit().toString()).thenComparingInt(MatrixZoomData::getBinSize));
        return result;
    }
    static final class Pixels {
        final int x,y,bits;
        Pixels(ContactRecord record) { x=record.getBinX();y=record.getBinY();bits=Float.floatToRawIntBits(record.getCounts()); }
    }
    public static void main(String[] args) throws Exception {
        if (args.length != 2) throw new IOException("Original input .hic and NEW complete witness required");
        File output = new File(args[1]); if (output.exists()) throw new IOException("Never overwrite original witness");
        DatasetReaderV2 reader = new DatasetReaderV2(args[0]);
        try (DataOutputStream data = new DataOutputStream(new BufferedOutputStream(new FileOutputStream(output), 1048576))) {
            Dataset dataset = reader.read(); if (dataset.getVersion() != 8) throw new IOException("Expected exact original v8");
            string(data,"JUICER_HIC8_COMPLETE_SOURCE_WITNESS_V1"); data.writeInt(dataset.getVersion()); string(data,dataset.getGenomeId());
            TreeMap<String,Object> attributes = stringMap(field(dataset,"attributes")); data.writeInt(attributes.size());
            for (Map.Entry<String,Object> entry : attributes.entrySet()) { string(data,entry.getKey()); string(data,(String)entry.getValue()); }
            Chromosome[] chromosomes = dataset.getChromosomeHandler().getChromosomeArray(); data.writeInt(chromosomes.length);
            for (Chromosome chromosome : chromosomes) { data.writeInt(chromosome.getIndex()); string(data,chromosome.getName()); data.writeInt(chromosome.getLength()); }
            for (List<HiCZoom> list : Arrays.asList(dataset.getBpZooms(),dataset.getFragZooms())) {
                data.writeInt(list.size()); for (HiCZoom zoom : list) data.writeInt(zoom.getBinSize());
            }
            TreeMap<String,Object> index = stringMap(field(reader,"masterIndex")); data.writeInt(index.size());
            for (String key : index.keySet()) {
                Matrix matrix = reader.readMatrix(key); if (matrix == null) throw new IOException("Original indexed matrix unreadable: "+key);
                string(data,key); List<MatrixZoomData> levels = zoomList(matrix); data.writeInt(levels.size()); matrices++;
                for (MatrixZoomData level : levels) {
                    string(data,level.getZoom().getUnit().toString()); data.writeInt(level.getBinSize()); zooms++;
                    List<Pixels> pixels = new ArrayList<Pixels>(); List<Integer> blocks = reader.getBlockNumbers(level); if (blocks == null) throw new IOException("Original complete block index missing");
                    for (int number : blocks) {
                        Block block = reader.readNormalizedBlock(number,level,NormalizationHandler.NONE); if (block == null) throw new IOException("Original indexed block unreadable");
                        for (ContactRecord record : block.getContactRecords()) {
                            if (pixels.size() >= 5000000) throw new IOException("Entire original zoom exceeds declared reference-driver capacity"); pixels.add(new Pixels(record));
                        }
                    }
                    Collections.sort(pixels,(a,b) -> { int compare=Integer.compare(a.x,b.x); if(compare==0)compare=Integer.compare(a.y,b.y);if(compare==0)compare=Integer.compareUnsigned(a.bits,b.bits);return compare; });
                    data.writeInt(pixels.size()); for(Pixels pixel:pixels) { data.writeInt(pixel.x);data.writeInt(pixel.y);data.writeInt(pixel.bits);records++; }
                }
            }
            TreeMap<String,ExpectedValueFunctionImpl> expectations = new TreeMap<String,ExpectedValueFunctionImpl>();
            for (ExpectedValueFunction function : dataset.getExpectedValueFunctionMap().values()) {
                if (!(function instanceof ExpectedValueFunctionImpl)) throw new IOException("Unexpected original expected-vector implementation");
                ExpectedValueFunctionImpl vector=(ExpectedValueFunctionImpl)function;String key=vector.getNormalizationType().getLabel()+"_"+vector.getUnit()+"_"+vector.getBinSize();
                if (expectations.put(key,vector)!=null)throw new IOException("Repeated original expectation key");
            }
            data.writeInt(expectations.size());
            for (Map.Entry<String,ExpectedValueFunctionImpl> entry:expectations.entrySet()) {
                string(data,entry.getKey()); ExpectedValueFunctionImpl vector=entry.getValue(); double[] values=vector.getExpectedValues();data.writeInt(values.length);
                for(double value:values){data.writeLong(Double.doubleToRawLongBits(value));expectedValues++;}
                TreeMap<Integer,Double> factors=new TreeMap<Integer,Double>(vector.getNormFactors());data.writeInt(factors.size());
                for(Map.Entry<Integer,Double> factor:factors.entrySet()){data.writeInt(factor.getKey());data.writeLong(Double.doubleToRawLongBits(factor.getValue()));}
            }
            TreeMap<String,Preprocessor.IndexEntry> vectors=new TreeMap<String,Preprocessor.IndexEntry>(reader.getNormVectorIndex()==null?Collections.<String,Preprocessor.IndexEntry>emptyMap():reader.getNormVectorIndex());data.writeInt(vectors.size());
            try(RandomAccessFile file=new RandomAccessFile(args[0],"r")) {
                for(Map.Entry<String,Preprocessor.IndexEntry> entry:vectors.entrySet()) {
                    string(data,entry.getKey());Preprocessor.IndexEntry position=entry.getValue();file.seek(position.position);byte[] payload=new byte[position.size];file.readFully(payload);
                    try(LittleEndianInputStream originalDecoder=new LittleEndianInputStream(new ByteArrayInputStream(payload))){
                        int count=originalDecoder.readInt();if(count<0||count>10000000||position.size!=4L+8L*count)throw new IOException("Complete original normalization-vector payload size differs");
                        data.writeInt(count);for(int i=0;i<count;i++){data.writeLong(Double.doubleToRawLongBits(originalDecoder.readDouble()));normalizationValues++;}
                    }
                    String key=entry.getKey();int last=key.lastIndexOf('_'),unitDelimiter=key.lastIndexOf('_',last-1),chrDelimiter=key.lastIndexOf('_',unitDelimiter-1);
                    NormalizationType type=dataset.getNormalizationHandler().getNormTypeFromString(key.substring(0,chrDelimiter));int chr=Integer.parseInt(key.substring(chrDelimiter+1,unitDelimiter));HiC.Unit unit=HiC.Unit.valueOf(key.substring(unitDelimiter+1,last));int bin=Integer.parseInt(key.substring(last+1));
                    if(reader.readNormalizationVector(type,chr,unit,bin)==null)unavailableApiVectors++;
                }
            }
        } finally { reader.close(); }
        System.out.println("COMPLETE_ORIGINAL_HIC8_WITNESS matrices="+matrices+" zooms="+zooms+" records="+records+" expected_values="+expectedValues+" normalization_values="+normalizationValues+" unavailable_api_vectors="+unavailableApiVectors);
    }
}
