#include "mini_test.h"
#include "session_config.h"

using namespace laika_cpp::mini_test;

namespace laika_cpp {

    MINI_TEST("SessionConfig", "Runtime Modification") {
        // using laika_cpp::LAIKA_CONFIG;
        // using laika_cpp::SessionConfig;

        LAIKA_CONFIG.reset();

        SessionConfig config;
        const SessionConfig other;

        MINI_CHECK(!config.explode_mesh_faces);
        MINI_CHECK(config.scale_factor == 1.0);

        config.explode_mesh_faces = true;
        config.scale_factor = 0.001;

        MINI_CHECK(config.explode_mesh_faces);
        MINI_CHECK(config.scale_factor == 0.001);
        MINI_CHECK(!other.explode_mesh_faces);
        MINI_CHECK(other.scale_factor == 1.0);
        MINI_CHECK(!LAIKA_CONFIG.explode_mesh_faces);
        MINI_CHECK(LAIKA_CONFIG.scale_factor == 1.0);

        LAIKA_CONFIG.explode_mesh_faces = true;
        LAIKA_CONFIG.scale_factor = 0.001;

        MINI_CHECK(LAIKA_CONFIG.explode_mesh_faces);
        MINI_CHECK(LAIKA_CONFIG.scale_factor == 0.001);

        LAIKA_CONFIG.reset();

        MINI_CHECK(!LAIKA_CONFIG.explode_mesh_faces);
        MINI_CHECK(LAIKA_CONFIG.scale_factor == 1.0);

        config.reset();

        MINI_CHECK(!config.explode_mesh_faces);
        MINI_CHECK(config.scale_factor == 1.0);
    }

}
