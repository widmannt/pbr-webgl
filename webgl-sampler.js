class SamplerProgram extends WebGL2ProgramContainer {

    constructor(gl, macros) {
        const glUtils = WebGL2Utils.from(gl);

        const program = glUtils.createProgramFromSources(
            SamplerProgram.vertShaderSource.trim(), SamplerProgram.fragShaderSource.trim(), macros);

        super(gl, program);

        const cameraBuffer = new glUtils.UniformBuffer(SamplerProgram.CAMERA_BLOCK_BINDING, gl.DYNAMIC_DRAW);
        gl.uniformBlockBinding(
            program, gl.getUniformBlockIndex(program, "CameraGeometry"), SamplerProgram.CAMERA_BLOCK_BINDING);

        // The buffer remains bound, so this affects all programs that use the same block.
        this.setCamera = (location, focalLength, cameraX, cameraY, cameraZ) => {
            // Only std140 layout supported in uniform blocks
            cameraBuffer.update([
                ...location, focalLength,
                ...cameraX, 0,
                ...cameraY, 0,
                ...cameraZ, 0
            ]);
        };
    }

}

SamplerProgram.CAMERA_BLOCK_BINDING = 0;

SamplerProgram.vertShaderSource = `
    #version 300 es

    const vec2 vertices[4] = vec2[] (
        vec2(-1.0, 1.0),
        vec2(-1.0, -1.0),
        vec2(1.0, 1.0),
        vec2(1.0, -1.0)
    );

    void main() {
        gl_Position = vec4(vertices[gl_VertexID], 0.0, 1.0);
    }
`;

/**
 * The scene and everything that is required to trace paths, no matter where they start.
 */
SamplerProgram.commonSource = `
    precision highp float;
    precision highp int;
    precision highp sampler2D;

    const float PI = radians(180.0);
    const float TWOPI = 2.0*PI;
    const float MAX_VALUE = intBitsToFloat(0x7f7fffff);
    const float INF = intBitsToFloat(0x7f800000);
    const float NAN = intBitsToFloat(0x7fc00000);

    // Connect paths from the camera with paths from the light source. This is a constant, because otherwise it would slow
    // down the program even if it is disabled.
    const bool pathConnections = PATH_CONNECTIONS == 1;

    // Upper limit for the survival probability in Russian roulette. This ensures that paths are terminated even if all
    // materials are perfectly reflective. It doesn't affect the expected result, only noise and render time.
    const float MAX_SURVIVAL_PROBABILITY = 0.95;

    struct Material {
        uint type;
        vec4 data;
    };

    const uint M_EMISSIVE = 0u;
    const uint M_DIFFUSE = 1u;
    const uint M_DIELECTRIC = 3u;

    #define EMISSIVE(r, g, b, i) Material(M_EMISSIVE, i*vec4(r, g, b, 0.0))
    #define DIFFUSE(r, g, b) Material(M_DIFFUSE, vec4(r, g, b, 0.0))
    #define GLASS(ior) ABSORBING_GLASS(ior, 0.0, 0.0, 0.0)
    // r, g, b: Absorption coefficients, light is reduced to exp(-coefficient*distance) inside of the glass.
    #define ABSORBING_GLASS(ior, r, g, b) Material(M_DIELECTRIC, vec4(r, g, b, ior))
    const vec4 VACUUM = vec4(0.0, 0.0, 0.0, 1.0); // Medium outside of all objects, same layout as the data of dielectrics

    struct Ray {
        vec3 origin;
        vec3 direction;
        float t;
    };

    struct Interaction {
        vec3 outgoing;
        vec3 location;
        vec3 normal;
        Material material;
    };

    struct PathState {
        Ray ray;
        vec3 radiance; // Light that was collected so far
        vec3 beta; // Weight of the light that arrives along the ray
        vec4 medium; // Medium that contains the ray, same layout as the data of dielectrics
        uint bounce;
        bool includeEmission; // False if light sources were already sampled directly at the origin of the ray
        float directionPdf; // Probability density of the direction of the ray, 0 if it was not chosen by a diffuse material
        float otherDensities; // Sum for all other ways to find the same path that are known so far, see heuristicWeight()
        float lightTracingDensity; // The same for light tracing, which is not used for all paths. Only known for paths from
                                   // the camera.
    };

    struct Primitive {
        uint type;
        vec3[4] data;
        Material material;
    };


    const uint P_HALFSPACE = 1u;
    const uint P_SPHERE = 2u;

    #define HALFSPACE(location, normal, material) Primitive(P_HALFSPACE, vec3[](location, normal, vec3(0.0), vec3(0.0)), material)
    #define SPHERE(center, radius, material) Primitive(P_SPHERE, vec3[](center, vec3(radius, 0.0, 0.0), vec3(0.0), vec3(0.0)), material)

    uniform bool russianRoulette; // If disabled, paths are only terminated by the maximum number of bounces.
    uniform uint maxBounces;
    uniform bool nextEventEstimation; // If disabled, light sources are only found by chance.

    uniform CameraGeometry {
        vec3 cameraLocation;
        float focalLength;
        vec3 cameraX;
        vec3 cameraY;
        vec3 cameraZ;
    };

    uniform vec2 resolution;
    uniform uint lightPaths; // Number of paths per sample that start at the light source, for the whole image
    uniform float heuristicExponent; // 1: balance heuristic, 2: power heuristic



    // Not using isnan() and isinf(), because compilers are allowed to assume that these values don't exist.
    bool isFinite(vec3 v) {
        return all(lessThan(floatBitsToUint(v) & 0x7fffffffu, uvec3(0x7f800000u)));
    }

    ${RandomNumbers.source}

    vec3 orientedNormal(Interaction i) {
        return dot(i.outgoing, i.normal) > 0.0 ? -i.normal : i.normal;
    }

    vec3 transformLocal(vec3 v, vec3 normal) {
        float s = normal.z < 0.0 ? -1.0 : 1.0; // can't use sign() because of value 0
        float a = -1.0/(s + normal.z);
        float b = a*normal.x*normal.y;

        vec3 b1 = vec3(1.0 + s*a*normal.x*normal.x, s*b, -s*normal.x);
        vec3 b2 = vec3(b, s + a*normal.y*normal.y, -normal.y);

        return v.x*b1 + v.y*b2 + v.z*normal;
    } // Source: Tom Duff et al., "Building an Orthonormal Basis, Revisited"

    vec3 sampleHemisphereCosine(vec3 normal, vec2 random) {
        float theta = TWOPI*random.x;
        float u = random.y;
        vec3 direction = vec3(sqrt(u) * vec2(cos(theta), sin(theta)), sqrt(1.0 - u));
        return transformLocal(normalize(direction), normal); // The precision of sin() and cos() is limited.
    }

    void offsetLocation(inout vec3 location, vec3 normal) {
        const float threshold = 1.0/32.0;
        const float floatScale = 1.0/65536.0;
        const float intScale = 256.0;

        vec3 o = intScale*normal;
        ivec3 intOffset = ivec3(mix(o, -o, lessThan(location, vec3(0.0))));
        vec3 intOffsetLocation = intBitsToFloat(floatBitsToInt(location) + intOffset);
        vec3 floatOffsetLocation = location + floatScale*normal;

        location = mix(intOffsetLocation, floatOffsetLocation, lessThan(abs(location), vec3(threshold)));
    } // Source: Carsten Wächter and Nikolaus Binder, "A Fast and Robust Method for Avoiding Self-Intersection"

    /**
     * Update the closest interaction. This may only be called if t is positive and less than r.t.
     *
     * Touching objects behave as if they were glued together: Entering an object takes precedence over leaving another one
     * at the same location, so leaving is treated as if it was slightly further away. The distance is the upper limit for
     * the effect of offsetLocation(), because smaller gaps would be skipped anyway. Therefore, r.t is not exact.
     */
    void updateInteraction(float t, vec3 location, vec3 normal, Material m, inout Ray r, inout Interaction i) {
        float cosTheta = dot(r.direction, normal);
        if (m.type == M_DIELECTRIC && cosTheta > 0.0) {
            vec3 l = abs(location);
            t += max(1.0/65536.0, max(l.x, max(l.y, l.z))/32768.0)/cosTheta;
            if (t >= r.t) return;
        }

        r.t = t;
        i = Interaction(r.direction, location, normal, m);
    }

    vec2 intersectHalfspace(vec3 location, vec3 normal, Ray r, out vec3[2] locations, out vec3[2] normals) {
        float d = dot(r.direction, normal);
        if (d == 0.0) return vec2(0.0, 0.0);

        float t = dot(location - r.origin, normal)/d;
        vec3 l = r.origin + t*r.direction;

        locations = vec3[](l, l);
        normals = vec3[](normal, normal);
        return d < 0.0 ? vec2(-INF, t) : vec2(t, INF);
    }

    vec2 intersectSphere(vec3 center, float radius, Ray r, out vec3[2] locations, out vec3[2] normals) {
        vec3 f = r.origin - center;

        float r2 = radius*radius;
        float b = -dot(f, r.direction); // b < 0 => center is behind the ray
        vec3 g = f + b*r.direction;

        float D = r2 - dot(g, g);
        if (D <= 0.0) return vec2(0.0);

        float c = dot(f, f) - r2; // c > 0 => ray starts outside
        float sqrtD = sqrt(D);
        float q = b > 0.0 ? b + sqrtD : b - sqrtD;
        vec3 v = sqrtD*r.direction;

        /*normals = vec3[](normalize(g - v), normalize(g + v));
        locations = vec3[](center + radius*normals[0], center + radius*normals[1]);
        vec2 interval = vec2(c/q, q);

        bool swap = interval[0] > interval[1];
        //normals = vec3[](normals[int(swap)], normals[int(!swap)]);
        //locations = vec3[](locations[int(swap)], locations[int(!swap)]);
        return swap ? interval.ts : interval;*/

        //FIXME: For testing purposes.
        vec2 interval = vec2(min(c/q, q), max(c/q, q));
        locations = vec3[](r.origin + interval[0]*r.direction, r.origin + interval[1]*r.direction);
        normals = vec3[](normalize(locations[0] - center), normalize(locations[1] - center));
        return interval;
    } // Source: Eric Haines et al., "Precision Improvements for Ray/Sphere Intersection"

    /**
     * Choose a direction from the location towards the sphere. All directions within the cone that contains the visible
     * part of the sphere are equally likely. The location has to be outside of the sphere.
     *
     * pdf: probability density with respect to solid angle
     */
    vec3 sampleSphere(vec3 center, float radius, vec3 location, vec2 random, out float pdf) {
        vec3 f = center - location;
        float d2 = dot(f, f);

        float sin2ThetaMax = radius*radius/d2;
        float cosThetaMax = sqrt(max(0.0, 1.0 - sin2ThetaMax));
        float h = sin2ThetaMax/(1.0 + cosThetaMax); // 1.0 - cosThetaMax, but precise for small angles
        pdf = 1.0/(TWOPI*h);

        float x = h*random.x; // 1.0 - cosTheta
        float phi = TWOPI*random.y;
        float cosTheta = 1.0 - x;
        float sin2Theta = x*(2.0 - x);

        vec3 direction = vec3(sqrt(sin2Theta)*vec2(cos(phi), sin(phi)), cosTheta);
        return normalize(transformLocal(direction, f/sqrt(d2)));
    }

    float sampleSpherePdf(vec3 center, float radius, vec3 location) {
        vec3 f = center - location;
        float sin2ThetaMax = radius*radius/dot(f, f);
        return (1.0 + sqrt(max(0.0, 1.0 - sin2ThetaMax)))/(TWOPI*sin2ThetaMax);
    }

    void intersectCylinder(vec3 pa, vec3 pb, float radius, Material m, inout Ray r, inout Interaction i) {
        vec3 ca = pb - pa;
        vec3 oc = r.origin - pa;

        float caca = dot(ca, ca);
        float card = dot(ca, r.direction);
        float caoc = dot(ca, oc);
        float a = caca - card*card;
        float b = caca*dot(oc, r.direction) - caoc*card;
        float c = caca*dot(oc, oc) - caoc*caoc - radius*radius*caca;
        float h = b*b - a*c;

        if (h < 0.0) return;
        h = sqrt(h);

        vec2 T = vec2((-b - h)/a, (-b + h)/a);
        vec2 Y = vec2(caoc) + T*card;

        bvec2 valid = bvec2(
            0.0 < T[0] && 0.0 < Y[0] && Y[0] < caca,
            0.0 < T[1] && 0.0 < Y[1] && Y[1] < caca
        );

        int index = int(!valid[0]);
        float t = valid[index] ? T[index] : 0.0;

        if (0.0 < t && t < r.t) {
            updateInteraction(t, r.origin + t*r.direction, (oc + t*r.direction - ca*Y[index]/caca)/radius, m, r, i);
        }
    } // Adapted from https://www.iquilezles.org/www/articles/intersectors/intersectors.htm

    void intersectBox(vec3 location, vec3 dimensions, Material m, inout Ray r, inout Interaction i) {
        // Avoid infinite values if the ray is parallel to a side, because their difference would be undefined.
        vec3 a = 1.0/mix(r.direction, vec3(1e-20), equal(r.direction, vec3(0.0)));
        vec3 b = a*(r.origin - location);
        vec3 c = 0.5*abs(a)*dimensions;

        vec3 t1 = -b - c;
        vec3 t2 = -b + c;
        float tN = max(max(t1.x, t1.y), t1.z);
        float tF = min(min(t2.x, t2.y), t2.z);

        if (tN > tF || tF < 0.0) return;

        bool inside = tN < 0.0;
        float t = inside ? tF : tN;

        // Always choose exactly one side, even if an edge is hit.
        vec3 d = inside ? t2 : -t1;
        int axis = d.x < d.y ? (d.x < d.z ? 0 : 2) : (d.y < d.z ? 1 : 2);
        vec3 normal = vec3(0.0);
        normal[axis] = (r.direction[axis] < 0.0) == inside ? -1.0 : 1.0;

        if (0.0 < t && t < r.t) {
            updateInteraction(t, r.origin + t*r.direction, normal, m, r, i);
        }
    } // Adapted from https://www.iquilezles.org/www/articles/intersectors/intersectors.htm

    vec2 intersectPrimitive(Primitive p, Ray r, out vec3[2] locations, out vec3[2] normals) {
        switch (p.type) {
            case P_HALFSPACE:
                return intersectHalfspace(p.data[0], p.data[1], r, locations, normals);
            case P_SPHERE:
                return intersectSphere(p.data[0], p.data[1][0], r, locations, normals);
            default:
                // Invalid primitive type.
                return vec2(INF);
        }
    }

    vec3 samplePrimitive(Primitive p, vec3 location, vec2 random, out float pdf) {
        switch (p.type) {
            case P_SPHERE:
                return sampleSphere(p.data[0], p.data[1][0], location, random, pdf);
            case P_HALFSPACE: // Not implemented.
            default: // Invalid primitive type.
                pdf = INF;
                return vec3(0.0);
        }
    }

    void intersectObject(Primitive p, inout Ray r, inout Interaction i) {
        vec3[2] locations;
        vec3[2] normals;
        vec2 interval = intersectPrimitive(p, r, locations, normals);

        int index = int(interval[0] <= 0.0);
        float t = interval[index];

        if (0.0 < t && t < r.t) {
            updateInteraction(t, locations[index], normals[index], p.material, r, i);
        }
    }

    int skipNonPositive(vec4 v) {
        bvec3 b = bvec3(v[0] <= 0.0, v[1] <= 0.0, v[2] <= 0.0);
        return int(b.s) + int(b.s && b.t) + int(b.s && b.t && b.p);
    }

    void intersectUnion(Primitive[2] p, inout Ray r, inout Interaction i) {
        vec3[2] l1;
        vec3[2] l2;
        vec3[2] n1;
        vec3[2] n2;
        vec2[2] T = vec2[](
            intersectPrimitive(p[0], r, l1, n1),
            intersectPrimitive(p[1], r, l2, n2)
        );

        // Sort intersections: min(T[0].s, T[1].s), min(T[0].t, T[1].t), max(T[0].s, T[1].s), max(T[0].t, T[1].t)
        bool lower = T[1].s < T[0].s;
        bool upper = T[1].t < T[0].t;
        ivec4 pMap = ivec4(int(lower), int(upper), int(!lower), int(!upper));
        ivec4 iMap = ivec4(0, 1, 0, 1);
        vec4 tValues = vec4(T[pMap[0]][iMap[0]], T[pMap[1]][iMap[1]], T[pMap[2]][iMap[2]], T[pMap[3]][iMap[3]]);

        bool skipInner = tValues[1] >= tValues[2];
        if (skipInner) {
            tValues[1] = 0.0;
            tValues[2] = 0.0;
        }

        int index = skipNonPositive(tValues);
        int primitive = pMap[index];
        int intersection = iMap[index];

        float t = tValues[index];
        vec3 location = vec3[2](l1[intersection], l2[intersection])[primitive];
        vec3 normal = vec3[2](n1[intersection], n2[intersection])[primitive];

        if (0.0 < t && t < r.t) {
            updateInteraction(t, location, normal, p[primitive].material, r, i);
        }
    }

    void intersectIntersection(Primitive[2] p, inout Ray r, inout Interaction i) {
        vec3[2] l1;
        vec3[2] l2;
        vec3[2] n1;
        vec3[2] n2;
        vec2[2] T = vec2[](
            intersectPrimitive(p[0], r, l1, n1),
            intersectPrimitive(p[1], r, l2, n2)
        );

        ivec2 pMap = ivec2(int(T[1].s > T[0].s), int(T[1].t < T[0].t));
        ivec2 iMap = ivec2(0, 1);
        vec2 tValues = vec2(T[pMap[0]][iMap[0]], T[pMap[1]][iMap[1]]);

        if (tValues[0] >= tValues[1]) return;

        int index = int(tValues[0] <= 0.0);
        int primitive = pMap[index];
        int intersection = iMap[index];

        float t = tValues[index];
        vec3 location = vec3[2](l1[intersection], l2[intersection])[primitive];
        vec3 normal = vec3[2](n1[intersection], n2[intersection])[primitive];

        if (0.0 < t && t < r.t) {
            updateInteraction(t, location, normal, p[primitive].material, r, i);
        }
    }

    Primitive[2] createLensCSG(vec3 location, vec3 direction, float r1, float r2, float thickness, float refractiveIndex) {
        float d = r1 + r2 - thickness;
        float a = 0.5*(r1*r1 - r2*r2 + d*d)/d;
        float b = d - a;

        vec3 l1 = location + a*direction;
        vec3 l2 = location - b*direction;

        Primitive s1 = SPHERE(l1, r1, GLASS(refractiveIndex));
        Primitive s2 = SPHERE(l2, r2, GLASS(refractiveIndex));
        return Primitive[](s1, s2);
    }

    const Primitive light = SPHERE(vec3(0.0, 0.0, 5.0), 0.5, EMISSIVE(1.0, 1.0, 1.0, 15.0));

    Interaction traceRay(inout Ray r) {
        Interaction i;

        intersectObject(light, r, i);
        intersectObject(HALFSPACE(vec3(0.0), vec3(0.0, 0.0, 1.0), DIFFUSE(0.95, 0.95, 0.95)), r, i); // Floor
        intersectObject(HALFSPACE(vec3(-3.5, 0.0, 0.0), vec3(1.0, 0.0, 0.0), DIFFUSE(0.9, 0.05, 0.05)), r, i); // Left wall
        intersectObject(HALFSPACE(vec3(3.5, 0.0, 0.0), vec3(-1.0, 0.0, 0.0), DIFFUSE(0.05, 0.9, 0.05)), r, i); // Right wall
        intersectObject(HALFSPACE(vec3(0.0, 3.0, 0.0), vec3(0.0, -1.0, 0.0), DIFFUSE(0.95, 0.95, 0.95)), r, i); // Back wall
        intersectObject(HALFSPACE(vec3(0.0, 0.0, 6.0), vec3(0.0, 0.0, -1.0), DIFFUSE(0.95, 0.95, 0.95)), r, i); // Ceiling

        intersectObject(SPHERE(vec3(2.0, -2.0, 1.0), 1.0, GLASS(1.5)), r, i);
        intersectBox(vec3(-2.5, 0.0, 2.0), vec3(1.0, 3.0, 4.0), DIFFUSE(0.2, 0.2, 0.8), r, i);
        intersectBox(vec3(1.5, 1.0, 1.5), vec3(1.0, 1.0, 3.0), DIFFUSE(0.2, 0.2, 0.2), r, i);
        intersectObject(SPHERE(vec3(-1.25, 0.0, 0.75), 0.75, DIFFUSE(0.95, 0.95, 0.95)), r, i);

        intersectBox(vec3(0.0, -3.0, 1.0), vec3(2.0, 1.0, 2.0), ABSORBING_GLASS(1.5, 1.2, 0.2, 0.4), r, i);

        return i;
    } // Scene is hard coded here.

    vec3 sampleLights(vec3 location, vec2 random, out float pdf) {
        // For multiple lights, choose one of them and use the average pdf of all lights for the resulting direction.
        return samplePrimitive(light, location, random, pdf);
    }

    /**
     * The probability density of sampleLights() for all directions that hit a light source.
     */
    float sampleLightsPdf(vec3 location) {
        return sampleSpherePdf(light.data[0], light.data[1][0], location);
    }

    /**
     * Choose a location on the surface of the light source, all of them are equally likely.
     */
    vec3 sampleLightSurface(vec2 random, out vec3 normal) {
        float z = 1.0 - 2.0*random.x;
        float phi = TWOPI*random.y;
        normal = normalize(vec3(sqrt(max(0.0, 1.0 - z*z))*vec2(cos(phi), sin(phi)), z));
        return light.data[0] + light.data[1][0]*normal;
    }

    float lightArea() {
        float radius = light.data[1][0];
        return 4.0*PI*radius*radius;
    }

    /**
     * The light that arrives directly from a light source in this direction, 0 if something else is in front of it.
     */
    vec3 directRadiance(vec3 location, vec3 direction) {
        Ray ray = Ray(location, direction, MAX_VALUE);
        Interaction i = traceRay(ray);
        return ray.t < MAX_VALUE && i.material.type == M_EMISSIVE ? i.material.data.rgb : vec3(0.0);
    }

    float dielectricReflectance(float cosThetaI, float eta) {
        float sinThetaI = sqrt(max(0.0, 1.0 - cosThetaI*cosThetaI));
        float sinThetaT = eta*sinThetaI;
        if (sinThetaT >= 1.0) return 1.0; // Total internal reflection.

        float cosThetaT = sqrt(max(0.0, 1.0 - sinThetaT*sinThetaT));
        float etaCosThetaT = eta*cosThetaT;
        float etaCosThetaI = eta*cosThetaI;

        float rP = (cosThetaI - etaCosThetaT)/(cosThetaI + etaCosThetaT);
        float rS = (etaCosThetaI - cosThetaT)/(etaCosThetaI + cosThetaT);

        return 0.5*(rP*rP + rS*rS);
    }

    /*float conductorReflectance() {
        //TODO
    }*/

    /**
     * True if there is nothing between the two locations. The normals are on the side of the other location.
     */
    bool isVisible(vec3 from, vec3 fromNormal, vec3 to, vec3 toNormal) {
        offsetLocation(from, fromNormal);
        offsetLocation(to, toNormal);
        vec3 d = to - from;
        float t = length(d);
        Ray ray = Ray(from, d/t, t);
        traceRay(ray);
        return ray.t == t;
    }

    bool isDelta(Interaction i) {
        return i.material.type == M_DIELECTRIC;
    }

    /**
     * Choose the direction for the next ray and update the state of the path:
     *  - attenuation: is multiplied by the weight of the interaction
     *  - medium: is replaced if the path enters or leaves a dielectric
     */
    Ray sampleBSDF(Interaction i, vec2 random, inout vec3 attenuation, inout vec4 medium) {
        vec3 oNormal = orientedNormal(i);
        Ray incoming;

        switch (i.material.type) {
            case M_EMISSIVE:
                incoming = Ray(i.location, i.outgoing, MAX_VALUE);
                // Emissive materials are treated as non reflective.
                attenuation = vec3(0.0);
                break;

            case M_DIFFUSE:
                offsetLocation(i.location, oNormal);
                incoming = Ray(i.location, sampleHemisphereCosine(oNormal, random), MAX_VALUE);
                // bsdf = i.material.data.rgb/PI
                // pdf = abs(dot(incoming.direction, i.normal))/PI
                // attenuation *= abs(dot(incoming.direction, i.normal))*bsdf/pdf
                attenuation *= i.material.data.rgb;
                break;

            case M_DIELECTRIC:
                float cosTheta = -dot(i.outgoing, i.normal);
                vec4 nextMedium = cosTheta > 0.0 ? i.material.data : VACUUM;
                float eta = medium[3]/nextMedium[3];
                cosTheta = abs(cosTheta);

                float f = dielectricReflectance(cosTheta, eta);
                if (random.x < f) {
                    offsetLocation(i.location, oNormal);
                    incoming = Ray(i.location, reflect(i.outgoing, oNormal), MAX_VALUE);
                    // bsdf = f/abs(dot(incoming.direction, i.normal))
                    // pdf = f
                    // attenuation *= abs(dot(incoming.direction, i.normal))*bsdf/pdf
                } else {
                    offsetLocation(i.location, -oNormal);
                    incoming = Ray(i.location, refract(i.outgoing, oNormal, eta), MAX_VALUE);
                    // bsdf = (1.0 - f)*eta*eta/abs(dot(incoming.direction, i.normal))
                    // pdf = 1.0 - f
                    // attenuation *= abs(dot(incoming.direction, i.normal))*bsdf/pdf
                    attenuation *= eta*eta;
                    medium = nextMedium;
                }
                break;

            default:
                // Invalid material type.
                break;
        }

        return incoming;
    }

    vec3 evaluateBSDF(Interaction i, vec3 incoming) {
        vec3 bsdf;

        switch (i.material.type) {
            case M_DIFFUSE:
                bsdf = i.material.data.rgb/PI;
                break;
            case M_EMISSIVE:
            case M_DIELECTRIC:
                bsdf = vec3(0.0);
                break;
            default:
                // Invalid material type.
                break;
        }

        return bsdf;
    }

    /**
     * The probability density of the directions that are chosen by sampleBSDF(), 0 for discrete directions.
     */
    float sampleBSDFPdf(Interaction i, vec3 incoming) {
        return i.material.type == M_DIFFUSE ? abs(dot(incoming, i.normal))/PI : 0.0;
    }

    /**
     * The weight of a path if the same path can also be found in other ways (multiple importance sampling). The weights
     * of all ways add up to 1.
     *
     * A path from the camera to the light source can be found by chance or by connecting two parts of it, one from the
     * camera and one from the light source. Every connection between diffuse surfaces is a different way: The first one
     * is light tracing, the last one is next event estimation. All probability densities are relative to finding the path
     * by chance. The ratio only depends on the connection itself, because everything else is equally likely in both
     * directions: Diffuse materials and the light source use the same cosine-weighted distribution, and dielectrics
     * reflect with the same probability.
     *
     * densityRatio: the relative density of the way that was used
     * otherDensities: the sum of all others, each of them transformed by heuristicDensity()
     */
    float heuristicWeight(float densityRatio, float otherDensities) {
        return 1.0/(1.0 + otherDensities/pow(densityRatio, heuristicExponent));
    }

    float heuristicDensity(float densityRatio) {
        return pow(densityRatio, heuristicExponent);
    }

    /**
     * The density for the connection to a light source, relative to hitting it by chance.
     */
    float directDensityRatio(float lightPdf, float bsdfPdf) {
        return lightPdf/bsdfPdf;
    }

    /**
     * The density for the connection of two interactions, relative to finding the second one by chance.
     *
     * squaredDistance: between both interactions
     * directionPdf: density of the direction that leads from one interaction to the other one
     * cosTheta: between this direction and the normal of the other interaction
     * ior: refractive index of the medium between them, because refraction changes the density of the directions
     */
    float connectionDensityRatio(float squaredDistance, float directionPdf, float cosTheta, float ior) {
        return ior*ior*squaredDistance/(lightArea()*directionPdf*cosTheta);
    }

    vec3 sampleDirectIllumination(Interaction i, vec2 random, float otherDensities) {
        vec3 oNormal = orientedNormal(i);
        offsetLocation(i.location, oNormal);

        float pdf;
        vec3 incoming = sampleLights(i.location, random, pdf);

        vec3 bsdf = evaluateBSDF(i, incoming);
        float cosTheta = dot(incoming, oNormal);
        if (bsdf == vec3(0.0) || cosTheta <= 0.0) return vec3(0.0);

        // Without connections, no other way is used for these paths.
        float weight = pathConnections
            ? heuristicWeight(directDensityRatio(pdf, sampleBSDFPdf(i, incoming)), otherDensities) : 1.0;
        return weight*cosTheta*bsdf*directRadiance(i.location, incoming)/pdf;
    }

    /**
     * The number of pixels per area of the surface, as seen from the camera.
     */
    float pixelDensity(Interaction i) {
        vec3 d = i.location - cameraLocation;
        float depth = -dot(d, cameraZ);
        float scale = 0.5*min(resolution.x, resolution.y)*focalLength;
        return scale*scale*abs(dot(d, i.normal))/(depth*depth*depth);
    }

    /**
     * The density for the connection of the first interaction to the camera, relative to finding the path by chance.
     */
    float lightTracingDensityRatio(Interaction first) {
        if (lightPaths == 0u) return 0.0; // Avoid 0/0 if the surface is seen from the side.
        return float(lightPaths)/(lightArea()*pixelDensity(first));
    }

    /**
     * Consider that the last two interactions of the path can also be connected.
     */
    void addConnectionDensity(inout PathState path, Interaction i) {
        if (!pathConnections || path.directionPdf == 0.0 || isDelta(i)) return;

        vec3 d = i.location - path.ray.origin;
        float cosTheta = abs(dot(path.ray.direction, i.normal));
        path.otherDensities += heuristicDensity(
            connectionDensityRatio(dot(d, d), path.directionPdf, cosTheta, path.medium[3]));
    }

    /**
     * True if light tracing is used for paths that start with this interaction, as seen from the light source. Next event
     * estimation is more efficient if it is possible, so only caustics remain in this case.
     */
    bool isLightTracingUseful(Interaction first) {
        return !nextEventEstimation || isDelta(first);
    }

    /**
     * Update the densities of a path that started at the light source.
     */
    void addLightPathDensity(inout PathState path, Interaction i) {
        if (path.bounce > 0u) {
            addConnectionDensity(path, i);
        } else if (nextEventEstimation && !isDelta(i)) {
            path.otherDensities = heuristicDensity(
                directDensityRatio(sampleLightsPdf(i.location), sampleBSDFPdf(i, -path.ray.direction)));
        } else {
            path.otherDensities = 1.0; // Hitting the light source by chance
        }
    }

    PathState startLightPath() {
        vec4 random = randomBlock(0u);
        vec3 normal;
        vec3 location = sampleLightSurface(random.xy, normal);
        offsetLocation(location, normal);

        // The light source is assumed to be outside of all objects.
        Ray ray = Ray(location, sampleHemisphereCosine(normal, random.zw), MAX_VALUE);
        return PathState(ray, vec3(0.0), vec3(1.0), VACUUM, 0u, false, 0.0, 0.0, 0.0);
    }

    /**
     * Reduce the weight of the path by the absorption between the origin of the ray and the interaction.
     */
    void absorb(inout PathState path, Interaction i) {
        path.beta *= exp(-path.medium.rgb*distance(path.ray.origin, i.location)); // Beer-Lambert law
    }

    /**
     * Choose the next ray of the path.
     *
     * Returns false if the path is finished.
     */
    bool scatter(inout PathState path, Interaction i, vec2 random) {
        path.ray = sampleBSDF(i, random, path.beta, path.medium);
        path.directionPdf = sampleBSDFPdf(i, path.ray.direction);

        // This is always a bug. Without this check it might go unnoticed, because an invalid ray doesn't hit anything.
        if (!isFinite(path.ray.origin) || !isFinite(path.ray.direction) || !isFinite(path.beta)) {
            path.radiance = vec3(NAN);
            return false;
        }

        // Russian roulette: Randomly terminate paths with a low contribution and increase the weight of the others to
        // compensate for it. Refraction temporarily reduces beta inside of dielectrics by the square of the refractive
        // index, this has to be ignored.
        if (russianRoulette && path.bounce >= 2u) {
            float contribution = path.medium[3]*path.medium[3]*max(path.beta.r, max(path.beta.g, path.beta.b));
            float q = min(MAX_SURVIVAL_PROBABILITY, contribution); // Survival probability
            if (randomForRoulette(path.bounce) >= q) return false;
            path.beta /= q;
        }

        path.bounce += 1u;
        return path.beta != vec3(0.0);
    }
`;

SamplerProgram.fragShaderSource = `
    #version 300 es

    ${SamplerProgram.commonSource}

    uniform uint nSample; // Number of finished samples
    uniform uint samplesPerPass;
    uniform sampler2D pixelData; // rgb: sum of all samples, a: number of samples

    // Interactions of paths from the light source, see LightVertexProgram
    uniform sampler2D lightVertexLocations;
    uniform sampler2D lightVertexRadiances;
    uniform sampler2D lightVertexNormals;

    out vec4 outputData;

    /**
     * Start a new path at the camera.
     */
    PathState startPath(uint sampleIndex) {
        startSequence(uvec2(gl_FragCoord.xy), sampleIndex); // Every pixel has its own sequence.

        vec2 pxLocation = randomBlock(0u).xy - vec2(0.5);
        vec2 px = (2.0*(gl_FragCoord.xy + pxLocation) - resolution)/min(resolution.x, resolution.y);
        vec3 direction = normalize(px.x*cameraX + px.y*cameraY - focalLength*cameraZ);

        // The camera is assumed to be outside of all objects.
        return PathState(Ray(cameraLocation, direction, MAX_VALUE), vec3(0.0), vec3(1.0), VACUUM, 0u, true, 0.0, 0.0, 0.0);
    }

    /**
     * Connect the interaction to a random one of a path from the light source.
     */
    vec3 connectToLightPath(PathState path, Interaction i, float random) {
        ivec2 size = textureSize(lightVertexLocations, 0);
        int index = min(int(random*float(size.x*size.y)), size.x*size.y - 1);
        ivec2 texel = ivec2(index % size.x, index / size.x);

        vec4 radiance = texelFetch(lightVertexRadiances, texel, 0);
        if (radiance.rgb == vec3(0.0) || path.bounce + uint(radiance.a) + 1u > maxBounces) return vec3(0.0);

        vec4 location = texelFetch(lightVertexLocations, texel, 0);
        vec4 lightNormal = texelFetch(lightVertexNormals, texel, 0);
        vec3 oNormal = orientedNormal(i);

        vec3 d = location.xyz - i.location;
        float d2 = dot(d, d);
        if (d2 == 0.0) return vec3(0.0);
        float t = sqrt(d2);
        d /= t;

        float cosTheta = dot(d, oNormal);
        float lightCosTheta = -dot(d, lightNormal.xyz);
        vec3 bsdf = evaluateBSDF(i, d);
        if (bsdf == vec3(0.0) || cosTheta <= 0.0 || lightCosTheta <= 0.0) return vec3(0.0);
        if (!isVisible(i.location, oNormal, location.xyz, lightNormal.xyz)) return vec3(0.0);

        float densityRatio = connectionDensityRatio(d2, sampleBSDFPdf(i, d), lightCosTheta, path.medium[3]);
        float otherDensities = path.otherDensities + location.w + lightNormal.w*path.lightTracingDensity;
        float weight = heuristicWeight(densityRatio, otherDensities);
        vec3 transmittance = exp(-path.medium.rgb*t);
        return weight*cosTheta*lightCosTheta/d2*transmittance*bsdf*radiance.rgb;
    }

    /**
     * Add the light from the interaction to the path and choose the next ray.
     *
     * Returns false if the path is finished.
     */
    bool continuePath(inout PathState path, Interaction i) {
        if (path.ray.t >= MAX_VALUE) return false;

        absorb(path, i);
        vec4 random = randomForInteraction(path.bounce);

        if (i.material.type == M_EMISSIVE && path.includeEmission) {
            float weight = heuristicWeight(1.0, path.otherDensities + path.lightTracingDensity);
            path.radiance += weight*path.beta*i.material.data.rgb;
        }
        if (path.bounce > maxBounces) return false; // The last ray only has to find light sources.

        if (path.bounce > 0u) {
            addConnectionDensity(path, i);
        } else if (!isDelta(i)) {
            path.lightTracingDensity = heuristicDensity(lightTracingDensityRatio(i));
        }

        if (nextEventEstimation) {
            path.radiance += path.beta*sampleDirectIllumination(i, random.xy, path.otherDensities);
        }
        if (pathConnections && !isDelta(i)) {
            path.radiance += path.beta*connectToLightPath(path, i, randomForConnection(path.bounce));
        }

        path.includeEmission = !nextEventEstimation || isDelta(i); // Direct illumination is always 0 for dielectrics.
        return scatter(path, i, random.zw) && (path.bounce <= maxBounces || path.includeEmission);
    }



    void main() {
        // The texture still contains the previous image when the first sample is rendered.
        vec4 sum = nSample > 0u ? texelFetch(pixelData, ivec2(gl_FragCoord.xy), 0) : vec4(0.0);

        // The GPU processes pixels in groups that have to wait for the slowest one. With multiple samples, a pixel starts
        // the next path as soon as the previous one is finished, so the total amount of work is more balanced.
        uint sampleIndex = nSample;
        PathState path = startPath(sampleIndex);
        while (true) {
            Interaction i = traceRay(path.ray);
            if (!continuePath(path, i)) {
                sum += vec4(path.radiance, 1.0);
                sampleIndex += 1u;
                if (sampleIndex >= nSample + samplesPerPass) break;
                path = startPath(sampleIndex);
            }
        }

        outputData = sum;
    }
`;
