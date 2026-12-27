/**
 * Traces paths that start at the light source and connects them directly to the camera. Every path is a point that is
 * added to the pixel where it is visible.
 *
 * This is only done for light that was reflected or refracted by a dielectric first (caustics), because everything else
 * is sampled more efficiently by the paths that start at the camera.
 */
class LightTracerProgram extends WebGL2ProgramContainer {

    constructor(gl, macros) {
        const program = WebGL2Utils.from(gl).createProgramFromSources(
            LightTracerProgram.vertShaderSource.trim(), LightTracerProgram.fragShaderSource.trim(), macros);
        super(gl, program);

        gl.uniformBlockBinding(
            program, gl.getUniformBlockIndex(program, "CameraGeometry"), SamplerProgram.CAMERA_BLOCK_BINDING);
    }

}

LightTracerProgram.vertShaderSource = `
    #version 300 es

    ${SamplerProgram.commonSource}

    uniform uvec2 firstLightPath; // Number of paths that were finished by previous passes, lower and upper 32 bits

    flat out vec3 radiance;

    PathState startLightPath() {
        vec4 random = randomBlock(0u);
        vec3 normal;
        vec3 location = sampleLightSurface(random.xy, normal);
        offsetLocation(location, normal);

        // The light source is assumed to be outside of all objects.
        Ray ray = Ray(location, sampleHemisphereCosine(normal, random.zw), MAX_VALUE);
        return PathState(ray, vec3(0.0), vec3(1.0), VACUUM, 0u, false, 0.0);
    }

    /**
     * Determine where the location is visible in the image, in pixels. Returns false if it is outside of the image. This
     * doesn't check if there is something in front of it.
     */
    bool projectToImage(vec3 location, out vec2 pixel) {
        vec3 d = location - cameraLocation;
        float depth = -dot(d, cameraZ);
        if (depth <= 0.0) return false;

        vec2 px = focalLength/depth*vec2(dot(d, cameraX), dot(d, cameraY));
        pixel = 0.5*(px*min(resolution.x, resolution.y) + resolution);
        return all(greaterThanEqual(pixel, vec2(0.0))) && all(lessThan(pixel, resolution));
    }

    bool isVisibleFromCamera(Interaction i) {
        vec3 d = cameraLocation - i.location;
        vec3 oNormal = orientedNormal(i);
        if (dot(d, oNormal) <= 0.0) return false;

        offsetLocation(i.location, oNormal);
        d = cameraLocation - i.location;
        float t = length(d);
        Ray ray = Ray(i.location, d/t, t);
        traceRay(ray);
        return ray.t == t;
    }

    void main() {
        gl_PointSize = 1.0;
        gl_Position = vec4(2.0, 2.0, 2.0, 1.0); // Outside of the image
        radiance = vec3(0.0);

        // There is one sequence for the whole image, so the paths of every sample are evenly distributed. A new one is used
        // when there are no more indices left. All of them are different from the sequences of the pixels.
        uint index = firstLightPath.x + uint(gl_VertexID);
        uint overflow = index < firstLightPath.x ? 1u : 0u;
        startSequence(uvec2(firstLightPath.y + overflow, 0xffffffffu), index);

        // A point can only contribute to a single pixel, so choose one of the interactions. The probability is
        // proportional to the contribution.
        Interaction chosen;
        vec2 chosenPixel;
        vec3 chosenRadiance;
        float chosenImportance;
        float sumImportance = 0.0;

        PathState path = startLightPath();
        // The connection to the camera is an additional ray, so the longest paths are the same as from the camera.
        while (path.bounce < maxBounces) {
            Interaction i = traceRay(path.ray);
            if (path.ray.t >= MAX_VALUE) break;
            if (path.bounce == 0u && !isDelta(i)) break; // Already sampled by the paths from the camera.

            absorb(path, i);
            vec4 random = randomForInteraction(path.bounce);

            vec2 pixel;
            if (!isDelta(i) && projectToImage(i.location, pixel)) {
                // The light source emits the same radiance everywhere, so the emission is applied at the end:
                //     flux = PI*lightArea*emission*beta
                //     result = weight*flux*bsdf*pixelDensity/lightPaths
                float inverseRatio = 1.0/lightPathDensityRatio(i);
                vec3 value = heuristicWeight(inverseRatio)*PI*path.beta*evaluateBSDF(i, -path.ray.direction)*inverseRatio;
                float importance = max(value.r, max(value.g, value.b));
                sumImportance += importance;
                if (importance > 0.0 && random.x*sumImportance < importance) {
                    chosen = i;
                    chosenPixel = pixel;
                    chosenRadiance = value;
                    chosenImportance = importance;
                }
            }

            if (!scatter(path, i, random.zw)) {
                if (!isFinite(path.radiance)) {
                    // Make the error visible in the center of the image.
                    gl_Position = vec4(0.0, 0.0, 0.0, 1.0);
                    radiance = path.radiance;
                    return;
                }
                break;
            }
        }

        if (sumImportance > 0.0 && isVisibleFromCamera(chosen)) {
            gl_Position = vec4(2.0*(floor(chosenPixel) + vec2(0.5))/resolution - vec2(1.0), 0.0, 1.0);
            radiance = light.material.data.rgb*chosenRadiance*(sumImportance/chosenImportance);
        }
    }
`;

LightTracerProgram.fragShaderSource = `
    #version 300 es

    precision highp float;
    precision highp int;

    flat in vec3 radiance;

    out vec4 outputData;

    void main() {
        outputData = vec4(radiance, 0.0); // The samples are already counted by the paths from the camera.
    }
`;
