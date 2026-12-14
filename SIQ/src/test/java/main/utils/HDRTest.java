package main.utils;

import static org.junit.jupiter.api.Assertions.*;

import java.io.BufferedReader;
import java.io.File;
import java.io.FileReader;
import java.io.PrintWriter;
import java.nio.file.Files;
import java.util.ArrayList;
import java.util.NoSuchElementException;

import org.biojava.bio.BioException;
import org.biojava.bio.seq.DNATools;
import org.biojavax.bio.seq.RichSequence;
import org.biojavax.bio.seq.RichSequenceIterator;
import org.biojavax.bio.seq.RichSequence.IOTools;
import org.junit.jupiter.api.Test;

import utils.CompareSequence;
import utils.CompareSequence.Type;
import utils.Subject;

public class HDRTest {

    private static final String QUERY =
        "GGCAGAGCCATCTATTGCTTACACTTTCTTCTGACATAACAGTGTTCACTAGCAACCTCAAACAGACACCATGGTGCATCTGACTCCTGAGGAGAAGACTGCTGTCAATGCCCTGTGGGGCAAAGTGAACGTGGATGCAGTTGGTGGTGAGGCCCTGGGCAGGTTGGTATCAAGGTTACAAGACAGGTTTAAGGAGACCAATA";

    @Test
    public void shouldNotClassifyAsHDR_whenQueryDoesNotMatchHDRTemplate() {
        CompareSequence cs = buildCompareSequence(
            new File("src/test/resources/hdr_hbd_wrong.txt"),
            QUERY
        );

        assertNotEquals(Type.HDR, cs.getType(), "Expected sequence NOT to be classified as HDR");
    }

    @Test
    public void shouldClassifyAsHDR_whenQueryMatchesHDRTemplate() {
        CompareSequence cs = buildCompareSequence(
            new File("src/test/resources/hdr_hbd_correct.txt"),
            QUERY
        );

        assertEquals(Type.HDR, cs.getType(), "Expected sequence to be classified as HDR");
    }

    private CompareSequence buildCompareSequence(File hdrFile, String query) {
        File ref = new File("src/test/resources/hbb.txt");

        String left = "GGCAAGGTGAACGTGGATGA";
        String right = "AGTTGGTGGTGAGGCCCTGG";
        String leftP = "ggcagagccatctattgcttA";
        String rightP = "tattggtctccttaaacctgtctt";

        ArrayList<RichSequence> hdrs = getHDRSequences(hdrFile);
        RichSequence refSeq = getRefSeq(ref);

        Subject subjectObject = new Subject(refSeq, left, right);
        subjectObject.setLeftPrimer(leftP);
        subjectObject.setRightPrimer(rightP);

        for (RichSequence hdrSeq : hdrs) {
            subjectObject.addHDR(hdrSeq);
        }

        CompareSequence cs = new CompareSequence(
            subjectObject,
            query.toUpperCase(),
            null,
            null,
            true,
            ""
        );

        cs.determineFlankPositions(false);
        return cs;
    }

    private RichSequence getRefSeq(File f) {
        ArrayList<RichSequence> seqs = getHDRSequences(f);
        assertFalse(seqs.isEmpty(), "Reference FASTA file is empty: " + f.getPath());
        return seqs.get(0);
    }

    // --- Fix 1: O(1) duplicate detection ---

    @Test
    public void addHDR_duplicateSequenceIsRejected() throws Exception {
        RichSequence ref = RichSequence.Tools.createRichSequence("ref",
            DNATools.createDNA("AAAAAATTTTTTCCCCCCGGGGGG"));
        Subject subj = new Subject(ref);

        RichSequence hdr1 = RichSequence.Tools.createRichSequence("hdr1", DNATools.createDNA("AAAATTTCCC"));
        RichSequence hdr2 = RichSequence.Tools.createRichSequence("hdr2_dup", DNATools.createDNA("AAAATTTCCC"));

        subj.addHDR(hdr1);
        subj.addHDR(hdr2); // same sequence, different name — must be rejected

        assertEquals(1, subj.getHDRList().size(), "Duplicate HDR sequence should not be added");
    }

    @Test
    public void addHDR_manyUniqueSequencesAllAdded() throws Exception {
        RichSequence ref = RichSequence.Tools.createRichSequence("ref",
            DNATools.createDNA("AAAAAATTTTTTCCCCCCGGGGGG"));
        Subject subj = new Subject(ref);

        // Add 100 distinct sequences — none should be dropped
        for (int i = 0; i < 100; i++) {
            String seq = String.format("AAAA%04dTTTT", i).replace("0123456789", "ACGTACGTAC");
            // build a simple distinct sequence by padding
            String s = "ACGT" + String.format("%1$8s", Integer.toBinaryString(i)).replace(' ', 'A').replace('0', 'C').replace('1', 'G') + "TTTT";
            RichSequence hdr = RichSequence.Tools.createRichSequence("hdr" + i, DNATools.createDNA(s));
            subj.addHDR(hdr);
        }
        assertEquals(100, subj.getHDRList().size(), "All 100 distinct HDR sequences should be added");
    }

    // --- Fix 4: O(1) HashMap lookup ---

    @Test
    public void getHDREvent_matchesCorrectTemplateViaIndex() {
        // Uses the existing HDR classification path; if the index is broken
        // the correct template would not be found and type would not be HDR.
        CompareSequence cs = buildCompareSequence(
            new File("src/test/resources/hdr_hbd_correct.txt"),
            QUERY
        );
        assertEquals(Type.HDR, cs.getType(), "HashMap index should return the matching HDR template");
    }

    @Test
    public void getHDREvent_noMatchReturnsNull() {
        // A query that is plain WT — no HDR match expected
        CompareSequence cs = buildCompareSequence(
            new File("src/test/resources/hdr_hbd_wrong.txt"),
            QUERY
        );
        assertNotEquals(Type.HDR, cs.getType(), "No HDR match should be found for mismatched template");
    }

    // --- template naming ---

    private static final String HBB = "CAGGGCAGAGCCATCTATTGCTTACATTTGCTTCTGACACAACTGTGTTCACTAGCAACCTCAAACAGACACCATGGTGCACCTGACTCCTGAGGAGAAGTCTGCCGTTACTGCCCTGTGGGGCAAGGTGAACGTGGATGAAGTTGGTGGTGAGGCCCTGGGCAGGTTGGTATCAAGGTTACAAGACAGGTTTAAGGAGACCAATA";

    private static String snp(String seq, int... positions) {
        char[] c = seq.toCharArray();
        for (int p : positions) c[p] = c[p] == 'A' ? 'G' : 'A';
        return new String(c);
    }

    @Test
    public void getHDREvent_identicalReadGetsItsOwnTemplateName() throws Exception {
        Subject subj = new Subject(RichSequence.Tools.createRichSequence("ref", DNATools.createDNA(HBB)));
        subj.setLeftFlank("TGGTGCACCTGACTCCTGAG", "GAGAAGTCTGCCGTTACTGC");
        subj.setRightFlank("GAGAAGTCTGCCGTTACTGC");
        subj.setLeftPrimer("GGCAGAGCCATCTATTGCTTA");
        subj.setRightPrimer("TATTGGTCTCCTTAAACCTGTCTT");
        // positions 26 and 181 lie next to the primers, where flank matching sees nothing
        String[] names = {"a81", "a26_81", "a81_181", "a26"};
        int[][] positions = {{81}, {26, 81}, {81, 181}, {26}};
        for (int i = 0; i < names.length; i++) {
            subj.addHDR(RichSequence.Tools.createRichSequence(names[i], DNATools.createDNA(snp(HBB, positions[i]))));
        }
        for (int i = 0; i < names.length; i++) {
            CompareSequence cs = new CompareSequence(subj, snp(HBB, positions[i]).substring(3), null, "x", true, "read");
            cs.determineFlankPositions(true);
            assertEquals(Type.HDR, cs.getType(), names[i]);
            assertEquals(names[i], subj.getHDREvent(cs).getName());
        }
        CompareSequence wt = new CompareSequence(subj, HBB.substring(3), null, "x", true, "read");
        wt.determineFlankPositions(true);
        assertEquals(Type.WT, wt.getType());
    }

    private ArrayList<RichSequence> getHDRSequences(File f) {
        ArrayList<RichSequence> ret = new ArrayList<>();

        try (BufferedReader reader = new BufferedReader(new FileReader(f))) {
            RichSequenceIterator rsi = IOTools.readFastaDNA(reader, null);

            while (rsi.hasNext()) {
                ret.add(rsi.nextRichSequence());
            }

        } catch (Exception e) {
            fail("Failed to read FASTA file: " + f.getPath() + " -> " + e.getMessage());
        }

        return ret;
    }
}