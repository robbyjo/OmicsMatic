import java.io.*;
import java.nio.charset.StandardCharsets;
import java.util.*;
import juicebox.HiC;
import juicebox.data.*;
import juicebox.windowui.*;
import juicebox.tools.utils.original.Preprocessor;
import org.broad.igv.feature.Chromosome;
import htsjdk.tribble.util.LittleEndianInputStream;

/** Full indexed-vector diagnostics; no fitted values or inputs are altered. */
public final class OriginalJuicerNormalizationState {
    private OriginalJuicerNormalizationState() { }
    static final class Cis {
        long records,positiveRecords; double countSum;
    }
    public static void main(String[] args) throws Exception {
        if(args.length!=2||new File(args[1]).exists())throw new IOException("Original .hic and NEW diagnostics required");
        DatasetReaderV2 reader=new DatasetReaderV2(args[0]);long rows=0,unavailable=0,allNan=0,unavailablePositiveCis=0;
        try(Writer text=new BufferedWriter(new OutputStreamWriter(new FileOutputStream(args[1]),StandardCharsets.UTF_8));RandomAccessFile file=new RandomAccessFile(args[0],"r")) {
            Dataset dataset=reader.read();Map<String,Cis> cisCache=new HashMap<String,Cis>();
            text.write("key\tchromosome\tvalues\tnan\tpositive_finite\tnonpositive_finite\tinfinite\toriginal_API_available\tcis_records\tpositive_cis_records\tcis_count_sum\tstate\n");
            for(Map.Entry<String,Preprocessor.IndexEntry> entry:new TreeMap<String,Preprocessor.IndexEntry>(reader.getNormVectorIndex()).entrySet()){
                String key=entry.getKey();int last=key.lastIndexOf('_'),unitDelimiter=key.lastIndexOf('_',last-1),chrDelimiter=key.lastIndexOf('_',unitDelimiter-1);String typeName=key.substring(0,chrDelimiter);int chr=Integer.parseInt(key.substring(chrDelimiter+1,unitDelimiter));HiC.Unit unit=HiC.Unit.valueOf(key.substring(unitDelimiter+1,last));int bin=Integer.parseInt(key.substring(last+1));
                NormalizationType type=dataset.getNormalizationHandler().getNormTypeFromString(typeName);Chromosome chromosome=dataset.getChromosomeHandler().getChromosomeFromIndex(chr);if(chromosome==null)throw new IOException("Unestablished original chromosome");
                Preprocessor.IndexEntry position=entry.getValue();file.seek(position.position);byte[] raw=new byte[position.size];file.readFully(raw);long nan=0,positive=0,nonpositive=0,infinite=0;int count;
                try(LittleEndianInputStream original=new LittleEndianInputStream(new ByteArrayInputStream(raw))){
                    count=original.readInt();if(count<0||position.size!=4L+8L*count)throw new IOException("Complete vector payload differs");
                    for(int i=0;i<count;i++){double value=original.readDouble();if(Double.isNaN(value))nan++;else if(Double.isInfinite(value))infinite++;else if(value>0)positive++;else nonpositive++;}
                }
                boolean available=reader.readNormalizationVector(type,chr,unit,bin)!=null;
                String cisKey=chr+"_"+unit+"_"+bin;Cis cis=cisCache.get(cisKey);
                if(cis==null){
                    cis=new Cis();Matrix matrix=dataset.getMatrix(chromosome,chromosome);MatrixZoomData zoom=matrix==null?null:matrix.getZoomData(new HiCZoom(unit,bin));
                    if(zoom!=null)for(int number:reader.getBlockNumbers(zoom)){
                        Block block=reader.readNormalizedBlock(number,zoom,NormalizationHandler.NONE);if(block==null)throw new IOException("Original cis block missing");
                        for(ContactRecord record:block.getContactRecords()){float value=record.getCounts();cis.records++;cis.countSum+=value;if(value>0&&!Float.isInfinite(value))cis.positiveRecords++;}
                    }
                    cisCache.put(cisKey,cis);
                }
                String state=available?(positive>0?"SOURCE_API_AVAILABLE":"NO_POSITIVE_FINITE_NORMALIZATION_VALUES"):(cis.positiveRecords==0?"UNAVAILABLE_NO_POSITIVE_CIS_CONTACTS":"UNAVAILABLE_WITH_POSITIVE_CIS_CONTACTS");
                text.write(key+"\t"+chromosome.getName()+"\t"+count+"\t"+nan+"\t"+positive+"\t"+nonpositive+"\t"+infinite+"\t"+available+"\t"+cis.records+"\t"+cis.positiveRecords+"\t"+cis.countSum+"\t"+state+"\n");
                rows++;if(!available){unavailable++;if(cis.positiveRecords>0)unavailablePositiveCis++;}if(count>0&&nan==count)allNan++;
            }
        }finally{reader.close();}
        System.out.println("COMPLETE_ORIGINAL_NORMALIZATION_STATES vectors="+rows+" unavailable="+unavailable+" all_nan="+allNan+" unavailable_with_positive_cis="+unavailablePositiveCis);
    }
}
