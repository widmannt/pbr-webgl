/**
 * GLSL functions that provide the random numbers for all decisions. The method is selected at compile time, so there is
 * no cost for the others:
 *
 * - sequence "independent": Every number is independent of all others.
 * - sequence "sobol" or "sz": The samples of a sequence are distributed more evenly than independent ones, so there is
 *   less noise. SZ needs less computation time and is also perfectly stratified in four dimensions.
 *
 * Without scrambling, all sequences would be identical. The structure that makes them evenly distributed is preserved:
 *
 * - scrambling "owen": Randomly swap the halves of every elementary interval, independently of all others.
 * - scrambling "xor": Make the same decision for all intervals of the same size. This is faster, but more regular.
 */
class RandomNumbers {

    constructor() {
        throw TypeError("Illegal constructor");
    }

    /**
     * The preprocessor macros that select the method.
     *
     * @param {string} sequence "independent", "sobol" or "sz".
     * @param {string} scrambling "owen" or "xor". This has no effect on independent random numbers.
     *
     * @return {!Object<string, number>} The macros for WebGL2Utils.createProgramFromSources().
     */
    static macros({sequence, scrambling}) {
        return {
            ["SEQUENCE_" + sequence.toUpperCase()]: 1,
            ["SCRAMBLING_" + scrambling.toUpperCase()]: 1
        };
    }

    /**
     * Calculate the generator matrix for one dimension of the Sobol sequence.
     *
     * @param {number} degree The degree of the primitive polynomial.
     * @param {number} coefficients The inner coefficients of the polynomial, one per bit.
     * @param {number[]} directionNumbers The initial direction numbers, one per degree.
     *
     * @return {number[]} The columns of the matrix. The first digit of the result is the least significant bit.
     */
    static sobolMatrix(degree, coefficients, directionNumbers) {
        const m = directionNumbers.map(BigInt); // Up to 32 bits
        for (let k = degree; k < 32; ++k) {
            let value = m[k - degree] ^ m[k - degree] << BigInt(degree);
            for (let i = 1; i < degree; ++i) {
                if (coefficients >> degree - 1 - i & 1) value ^= m[k - i] << BigInt(i);
            }
            m.push(value);
        }

        // Column k consists of k + 1 digits, starting with the most significant bit.
        return m.map((value, k) => {
            const digits = value.toString(2).padStart(k + 1, "0");
            return parseInt([...digits].reverse().join(""), 2);
        });
    } // Source: Stephen Joe and Frances Y. Kuo, "Constructing Sobol sequences with better two-dimensional projections"

    /**
     * GLSL code that multiplies the bits of the index with the matrices for dimensions 3 and 4 of the Sobol sequence.
     */
    static sobolSource() {
        const x = RandomNumbers.sobolMatrix(2, 1, [1, 3]);
        const y = RandomNumbers.sobolMatrix(3, 1, [1, 3, 1]);
        return x.map((_, k) => `result ^= -(index >> ${k} & 1u) & uvec2(${x[k]}u, ${y[k]}u);`).join("\n        ");
    }

}

RandomNumbers.source = `
    uvec4 pcg4d(uvec4 v) {
        v = v*1664525u + 1013904223u;
        v.x += v.y*v.w;
        v.y += v.z*v.x;
        v.z += v.x*v.y;
        v.w += v.y*v.z;
        v ^= v >> 16u;
        v.x += v.y*v.w;
        v.y += v.z*v.x;
        v.z += v.x*v.y;
        v.w += v.y*v.z;
        return v;
    } // Source: Mark Jarzynski and Marc Olano, "Hash Functions for GPU Rendering"

    // Use the upper bits, because they are of higher quality.
    vec4 toFloat(uvec4 m) {
        m >>= 9; // Only keep as many bits as the mantissa has
        m |= 0x3F800000u; // Add mantissa bits to 1.0
        return uintBitsToFloat(m) - 1.0;
    } // Source: https://stackoverflow.com/a/17479300

    // Every decision always uses the same numbers, no matter what happened before: Block 0 is used for the start of the
    // path, followed by two blocks for every interaction. Connections use separate blocks.
    //
    //     void startSequence(uvec2 sequence, uint index)  Select a sequence and the index of the sample within it.
    //     vec4 randomBlock(uint block)                    Four numbers that are evenly distributed for the sequence.
    //     float randomNumber(uint block)                  The same for a single number.
    //
    // The numbers only depend on the parameters, so no state has to be stored between samples.

#ifdef SEQUENCE_INDEPENDENT

    uvec2 rngSequence;
    uint rngIndex;

    void startSequence(uvec2 sequence, uint index) {
        rngSequence = sequence;
        rngIndex = index;
    }

    vec4 randomBlock(uint block) {
        return toFloat(pcg4d(uvec4(rngSequence, rngIndex, block)));
    }

    float randomNumber(uint block) {
        return randomBlock(block).x;
    }

#else

    uvec2 rngSequence;
    uint rngSequenceSeed;
    uint rngReversedIndex;

    uvec4 reverseBits(uvec4 x) {
        x = (x >> 1 & 0x55555555u) | (x & 0x55555555u) << 1;
        x = (x >> 2 & 0x33333333u) | (x & 0x33333333u) << 2;
        x = (x >> 4 & 0x0f0f0f0fu) | (x & 0x0f0f0f0fu) << 4;
        x = (x >> 8 & 0x00ff00ffu) | (x & 0x00ff00ffu) << 8;
        return x >> 16 | x << 16;
    }

    uint reverseBits(uint x) {
        return reverseBits(uvec4(x)).x;
    }

    // Owen scrambling of numbers with reversed bits: Every bit is only affected by the less significant ones.
    uvec4 owenScramble(uvec4 x, uvec4 seed) {
        x ^= x*0x3d20adeau;
        x += seed;
        x *= seed >> 16 | 1u;
        x ^= x*0x05526c56u;
        x ^= x*0x53a22864u;
        return x;
    } // Source: Nathan Vegdahl, "Building a Better LK Hash"

    uint owenScramble(uint x, uint seed) {
        return owenScramble(uvec4(x), uvec4(seed)).x;
    }

    uvec4 scramble(uvec4 x, uvec4 seed) {
    #ifdef SCRAMBLING_XOR
        return x ^ seed;
    #else
        return owenScramble(x, seed);
    #endif
    }

    // Multiply the bits with the Pascal matrix modulo 2. This is dimension 2 of both sequences.
    uvec2 multiplyPascal(uvec2 x) {
        x ^= x >> 1 & 0x55555555u;
        x ^= x >> 2 & 0x33333333u;
        x ^= x >> 4 & 0x0f0f0f0fu;
        x ^= x >> 8 & 0x00ff00ffu;
        x ^= x >> 16;
        return x;
    }

    // All sequences return four numbers with reversed bits: The first digit is the least significant bit.
#ifdef SEQUENCE_SOBOL

    uvec4 sequence4D(uint index) {
        uvec2 result = uvec2(0u);
        ${RandomNumbers.sobolSource()}
        return uvec4(index, multiplyPascal(uvec2(index)).x, result);
    }

#else // SEQUENCE_SZ

    // The numbers consist of 16 digits in base 4, starting with the least significant one. These masks select the
    // digits with position % 3 == 1 and position % 3 == 2.
    const uint DIGITS_1 = 0x30c30c30u >> 2;
    const uint DIGITS_2 = 0x30c30c30u;

    // Multiply digit k with the k-th power of the matrix S = (0 1, 1 1). It is sufficient to consider k % 3, because
    // the third power is the identity. The second power is also the inverse.
    uint multiplyPowersOfS(uint x, uint digits1, uint digits2) {
        uint a = x & 0x55555555u;
        uint b = x >> 1 & 0x55555555u;
        uint s1 = b | (a ^ b) << 1;
        uint s2 = (a ^ b) | a << 1;
        return (x & ~(digits1 | digits2)) | (s1 & digits1) | (s2 & digits2);
    }

    uvec4 sequence4D(uint index) {
        // Multiply with the Pascal matrix, where every element is multiplied with a power of S. This is the same as a
        // multiplication with the powers of S, the Pascal matrix for digits in base 4 and the inverse powers of S.
        uint x = multiplyPowersOfS(index, DIGITS_1, DIGITS_2);
        x ^= x >> 2 & 0x33333333u;
        x ^= x >> 4 & 0x0f0f0f0fu;
        x ^= x >> 8 & 0x00ff00ffu;
        x ^= x >> 16;
        x = multiplyPowersOfS(x, DIGITS_2, DIGITS_1);

        uvec2 y = multiplyPascal(uvec2(index, x));
        return uvec4(index, y.x, x, y.y);
    } // Source: Abdalla G. M. Ahmed et al., "SZ Sequences: Binary-Based (0, 2^q)-Sequences"

#endif

    void startSequence(uvec2 sequence, uint index) {
        rngSequence = sequence;
        rngSequenceSeed = pcg4d(uvec4(sequence, 0xffffffffu, 0u)).x; // Different from all blocks
        rngReversedIndex = reverseBits(index);
    }

    // All blocks use the same four dimensions, so their samples have to be in a different order. Otherwise, the numbers
    // would depend on each other. This always requires Owen scrambling, because XOR would preserve the dependency.
    uint shuffledReversedIndex(uint seed) {
        seed *= 0x9e3779b1u;
        seed ^= seed >> 15;
        seed *= 0x2c1b3c6du;
        seed ^= seed >> 13;
        return owenScramble(rngReversedIndex, seed);
    }

    vec4 randomBlock(uint block) {
        uvec4 seed = pcg4d(uvec4(rngSequence, block, 0u));
        uint index = reverseBits(shuffledReversedIndex(seed.x ^ seed.w));
        return toFloat(reverseBits(scramble(sequence4D(index), seed)));
    }

    // Reversing the bits of the index already yields an evenly distributed sequence for a single dimension.
    float randomNumber(uint block) {
        return toFloat(uvec4(shuffledReversedIndex(rngSequenceSeed + block))).x;
    }

#endif

    vec4 randomForInteraction(uint bounce) {
        return randomBlock(2u*bounce + 1u);
    }

    float randomForRoulette(uint bounce) {
        return randomNumber(2u*bounce + 2u);
    }

    float randomForConnection(uint bounce) {
        return randomNumber(0x80000000u + bounce);
    }
`;
