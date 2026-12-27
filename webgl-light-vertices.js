/**
 * Traces paths that start at the light source and stores one interaction of every path in a texture. The paths from the
 * camera connect their own interactions to them, so light sources are found even if they are hard to reach directly.
 *
 * Every pixel of the output is a separate path. The stored interactions are used by all samples of a pass.
 */
class LightVertexProgram extends WebGL2ProgramContainer {

    constructor(gl, macros) {
        const program = WebGL2Utils.from(gl).createProgramFromSources(
            SamplerProgram.vertShaderSource.trim(), LightVertexProgram.fragShaderSource.trim(), macros);
        super(gl, program);
    }

}

/**
 * The content of the textures, one line for each of them:
 *  - xyz: location, w: PathState.otherDensities of the path from the light source
 *  - rgb: flux that arrives here, multiplied by the BSDF, a: number of bounces
 *  - xyz: normal on the side of the light, w: 1 if light tracing is used for the same path, otherwise 0
 */
LightVertexProgram.TEXTURES = 3;

LightVertexProgram.fragShaderSource = `
    #version 300 es

    ${SamplerProgram.commonSource}

    uniform uint nSample; // Number of finished samples
    uniform int lightVertexCacheWidth;

    layout(location = 0) out vec4 vertexLocation;
    layout(location = 1) out vec4 vertexRadiance;
    layout(location = 2) out vec4 vertexNormal;

    void main() {
        vertexLocation = vec4(0.0);
        vertexRadiance = vec4(0.0);
        vertexNormal = vec4(0.0);

        // Every pass has its own sequence. All of them are different from the sequences of the other paths.
        ivec2 pixel = ivec2(gl_FragCoord.xy);
        startSequence(uvec2(nSample, 0xfffffffeu), uint(pixel.y*lightVertexCacheWidth + pixel.x));

        // Choose one of the interactions. The probability is proportional to the reflected light.
        float chosenImportance = 0.0;
        float sumImportance = 0.0;

        float lightTracing = 0.0;

        PathState path = startLightPath();
        // The connection leads to at least one more interaction.
        while (path.bounce < maxBounces) {
            Interaction i = traceRay(path.ray);
            if (path.ray.t >= MAX_VALUE) break;

            absorb(path, i);
            addLightPathDensity(path, i);
            if (path.bounce == 0u && isLightTracingUseful(i)) lightTracing = 1.0;
            vec4 random = randomForInteraction(path.bounce);

            // Refraction changes beta by the square of the refractive index. This is only correct for paths from the
            // camera, so it has to be reverted if the interaction is inside of a dielectric.
            float ior = path.medium[3];
            vec3 value = ior*ior*path.beta*evaluateBSDF(i, -path.ray.direction);
            float importance = max(value.r, max(value.g, value.b));
            sumImportance += importance;
            if (importance > 0.0 && random.x*sumImportance < importance) {
                chosenImportance = importance;
                vertexLocation = vec4(i.location, path.otherDensities);
                vertexRadiance = vec4(value, float(path.bounce));
                vertexNormal = vec4(orientedNormal(i), lightTracing);
            }

            if (!scatter(path, i, random.zw)) {
                if (!isFinite(path.radiance)) {
                    vertexRadiance.rgb = path.radiance; // Make the error visible in the image.
                    return;
                }
                break;
            }
        }

        if (chosenImportance > 0.0) {
            // The light source emits the same radiance everywhere: flux = PI*lightArea*emission*beta
            vertexRadiance.rgb *= PI*lightArea()*light.material.data.rgb*(sumImportance/chosenImportance);
        }
    }
`;
