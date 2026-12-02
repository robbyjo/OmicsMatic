import java.util.Arrays;
import org.jlinalg.singlecell.ReferenceLabelScores;

/** Run with: java -cp omicsmatic-0.4.1.jar examples/ReferenceLabelScoresExample.java */
class ReferenceLabelScoresExample {
    public static void main(String[] args) {
        int[] classes = {0, 1, 0, -1}; // -1 is a missing reference label.
        double[][] scores = ReferenceLabelScores.scores(3, classes,
            new int[]{0, 2, 5, 6}, new int[]{0, 2, 1, 2, 3, 3},
            new double[]{.2, .8, .25, .25, .5, 1});
        double[][] expected = {{1, 0, 0}, {.25, .25, 0}, {0, 0, 0}};
        for (int query = 0; query < scores.length; query++) {
            if (!Arrays.equals(scores[query], expected[query])
                    || ReferenceLabelScores.firstMaximum(scores[query]) != 0)
                throw new AssertionError("Source score/missing-mass/tie semantics differ");
            System.out.println("query " + query + " scores=" + Arrays.toString(scores[query])
                + " firstMaximum=" + ReferenceLabelScores.firstMaximum(scores[query]));
        }
        System.out.println("Zero scores still select the first class in the source rule; review confidence before inference.");
    }
}
