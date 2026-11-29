import java.nio.*;
import java.nio.file.*;
import org.jlinalg.genetics.MungeSumstatsMath;
public class IntegerTieProbe {
 public static void main(String[] args)throws Exception {
  byte[] data=Files.readAllBytes(Path.of(args[0]));if(data.length!=1053*3*3*8)throw new Exception("Whole source population differs");ByteBuffer b=ByteBuffer.wrap(data).order(ByteOrder.LITTLE_ENDIAN);int differences=0,checked=0;StringBuilder rows=new StringBuilder("group\trow\tcases\tcontrols\texpected_R\tobserved_Java\n");
  for(int g=0;g<1053;g++){
   double[] cases=new double[3],controls=new double[3],expected=new double[3];for(int i=0;i<3;i++){cases[i]=b.getDouble();controls[i]=b.getDouble();expected[i]=b.getDouble();}
   int[] observed=MungeSumstatsMath.sampleSizes(cases,controls,MungeSumstatsMath.SampleSize.LDSC);
   for(int i=0;i<3;i++){checked++;if(observed[i]!=expected[i]){differences++;rows.append(g+1).append('\t').append(i+1).append('\t').append(cases[i]).append('\t').append(controls[i]).append('\t').append((int)expected[i]).append('\t').append(observed[i]).append('\n');}}
  }
  Files.writeString(Path.of(args[1]),rows,StandardOpenOption.CREATE_NEW);System.out.println("INTEGER_TIED_NORMALIZER_COMPARISONS "+checked+" DIFFERENCES "+differences);if(differences>0)System.exit(2);
 }
}
