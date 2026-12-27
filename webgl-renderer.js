class RendererProgram extends WebGL2ProgramContainer {

    constructor(gl) {
        const program = WebGL2Utils.from(gl).createProgramFromSources(
            RendererProgram.vertShaderSource.trim(), RendererProgram.fragShaderSource.trim());
        super(gl, program);

        gl.drawingBufferColorSpace = "srgb"; // Has to match the output of the fragment shader.
    }

}

RendererProgram.vertShaderSource = `
    #version 300 es

    const vec2 vertices[4] = vec2[] (
        vec2(-1.0,  1.0),
        vec2(-1.0, -1.0),
        vec2( 1.0,  1.0),
        vec2( 1.0, -1.0)
    );

    void main() {
        gl_Position = vec4(vertices[gl_VertexID], 0.0, 1.0);
    }
`;

RendererProgram.fragShaderSource = `
    #version 300 es

    precision highp float;
    precision highp int;
    precision highp sampler2D;

    uniform sampler2D pixelData; // rgb: sum of all samples, a: number of samples

    //uniform float blackLevel;
    //uniform float whiteLevel;
    //uniform bvec4 indicators;
    const float blackLevel = 0.0;
    const float whiteLevel = 1.0;
    const bvec4 indicators = bvec4(false, false, false, false);

    out vec4 pixelColor;

    vec3 applyIndicators(vec3 color) {
        bvec3 greaterThanOne = greaterThan(color, vec3(1.0));
        bvec3 lessThanZero = lessThan(color, vec3(0.0));
        bool isClipped = false;

        if (indicators[0] && all(greaterThanOne)) {
            color = vec3(1.0, 0.0, 0.0);
            isClipped = true;
        }

        if (indicators[1] && all(lessThanZero)) {
            color = vec3(0.0, 0.0, 1.0);
            isClipped = true;
        }

        if (indicators[2] && !isClipped && (any(greaterThanOne) || any(lessThanZero))) {
            color = vec3(1.0, 1.0, 0.0);
            isClipped = true;
        }

        if (indicators[3] && !isClipped) {
            color = vec3((color.r + color.g + color.b)/3.0);
        }

        return color;
    }

    // Not using isnan() and isinf(), because compilers are allowed to assume that these values don't exist.
    bool isFinite(vec3 v) {
        return all(lessThan(floatBitsToUint(v) & 0x7fffffffu, uvec3(0x7f800000u)));
    }

    vec3 sRGB(vec3 color) {
        bvec3 cutoff = lessThan(color, vec3(0.0031308));
        vec3 higher = vec3(1.055)*pow(color, vec3(1.0/2.4)) - vec3(0.055);
        vec3 lower = color*vec3(12.92);
        return mix(higher, lower, cutoff);
    }

    void main() {
        vec4 storedData = texelFetch(pixelData, ivec2(gl_FragCoord.xy), 0);

        // Invalid values are never supposed to occur. They remain in the sum of all samples, so make them visible.
        if (!isFinite(storedData.rgb)) {
            pixelColor = vec4(1.0, 0.0, 1.0, 1.0);
            return;
        }

        vec3 color = storedData.a > 0.0 ? storedData.rgb/storedData.a : vec3(0.0);

        //pixelColor.rgb = applyIndicators((color - vec3(blackLevel))/vec3(whiteLevel - blackLevel));

        float luma = dot(color, vec3(0.2126, 0.7152, 0.0722)); // Source: https://en.wikipedia.org/wiki/Relative_luminance
	    pixelColor.rgb = (1.0/(1.0 + luma))*color; // Basic tone mapping.

        //pixelColor.rgb = pow(pixelColor.rgb, vec3(1.0/2.2)); // Slightly faster approximation.
        pixelColor.rgb = sRGB(pixelColor.rgb);
    }
`;
