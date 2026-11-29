import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.omics.contact.JuicerHic8;

/** Complete native reference-format dump; values remain raw IEEE bit patterns. */
public final class NativeJuicerHicWitness {
    private NativeJuicerHicWitness() { }
    private record Pixel(int x,int y,int bits) { }
    static void string(DataOutputStream output,String text)throws IOException{byte[] raw=text.getBytes(StandardCharsets.UTF_8);output.writeInt(raw.length);output.write(raw);}
    public static void main(String[] args)throws Exception{
        if(args.length!=2||Files.exists(Path.of(args[1])))throw new IOException("Complete original map and NEW native witness required");
        var limits=new JuicerHic8.Limits(100000000000L,4000000,5000000,10000000,100000000,250000000,10000000);
        long zoomCount=0,records=0,expectedValues=0,normalizationValues=0,allNan=0,missing=0;int[] representations=new int[4];
        try(var file=new JuicerHic8(Path.of(args[0]),limits);var data=new DataOutputStream(new BufferedOutputStream(Files.newOutputStream(Path.of(args[1]),StandardOpenOption.CREATE_NEW),1048576))){
            string(data,"JUICER_HIC8_COMPLETE_SOURCE_WITNESS_V1");data.writeInt(8);var header=file.header();string(data,header.genomeId());
            var attributes=new TreeMap<>(header.attributes());data.writeInt(attributes.size());for(var item:attributes.entrySet()){string(data,item.getKey());string(data,item.getValue());}
            data.writeInt(header.chromosomes().size());for(var chr:header.chromosomes()){data.writeInt(chr.index());string(data,chr.name());data.writeInt(chr.length());}
            for(var list:List.of(header.basePairResolutions(),header.fragmentResolutions())){data.writeInt(list.size());for(int size:list)data.writeInt(size);}
            var matrices=new TreeMap<String,JuicerHic8.Matrix>();for(var matrix:file.matrices())if(matrices.put(matrix.key(),matrix)!=null)throw new IOException("Repeated complete native matrix");data.writeInt(matrices.size());
            for(var item:matrices.entrySet()){
                string(data,item.getKey());var zooms=new ArrayList<>(item.getValue().zooms());zooms.sort(Comparator.comparing(JuicerHic8.Zoom::unit).thenComparingInt(JuicerHic8.Zoom::binSize));data.writeInt(zooms.size());
                for(var zoom:zooms){
                    string(data,zoom.unit());data.writeInt(zoom.binSize());zoomCount++;var pixels=new ArrayList<Pixel>();
                    var census=file.visitRecords(zoom,(x,y,bits)->{if(pixels.size()>=5000000)throw new IOException("Whole zoom capacity exceeded");pixels.add(new Pixel(x,y,bits));});
                    representations[0]+=census.sparseShortBlocks();representations[1]+=census.sparseFloatBlocks();representations[2]+=census.denseShortBlocks();representations[3]+=census.denseFloatBlocks();missing+=census.denseMissingCells();
                    pixels.sort((a,b)->{int compare=Integer.compare(a.x(),b.x());if(compare==0)compare=Integer.compare(a.y(),b.y());if(compare==0)compare=Integer.compareUnsigned(a.bits(),b.bits());return compare;});
                    data.writeInt(pixels.size());for(var pixel:pixels){data.writeInt(pixel.x());data.writeInt(pixel.y());data.writeInt(pixel.bits());records++;}
                }
            }
            var expectations=new TreeMap<String,JuicerHic8.Expected>();for(var value:file.expectedValues())if(expectations.put(value.key(),value)!=null)throw new IOException("Repeated complete native expectation");data.writeInt(expectations.size());
            for(var item:expectations.entrySet()){
                string(data,item.getKey());var values=file.readExpectedBits(item.getValue());data.writeInt(values.length);for(long value:values){data.writeLong(value);expectedValues++;}
                var factors=item.getValue().chromosomeFactorBits();data.writeInt(factors.size());for(var factor:factors.entrySet()){data.writeInt(factor.getKey());data.writeLong(factor.getValue());}
            }
            var vectors=new TreeMap<String,JuicerHic8.Normalization>();for(var value:file.normalizations())if(vectors.put(value.key(),value)!=null)throw new IOException("Repeated complete native normalization");data.writeInt(vectors.size());
            for(var item:vectors.entrySet()){
                string(data,item.getKey());var values=file.readNormalizationBits(item.getValue());data.writeInt(values.length);boolean everyNan=values.length>0;
                for(long value:values){data.writeLong(value);normalizationValues++;everyNan&=Double.isNaN(Double.longBitsToDouble(value));}if(everyNan)allNan++;
            }
            System.out.println("COMPLETE_NATIVE_HIC8_WITNESS matrices="+matrices.size()+" zooms="+zoomCount+" records="+records+" expected_values="+expectedValues+" normalization_values="+normalizationValues+" all_nan_vectors="+allNan+" codecs="+Arrays.toString(representations)+" dense_missing_cells="+missing);
        }
    }
}
