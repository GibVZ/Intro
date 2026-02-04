#include <iostream>
#include <cmath>
#include <fstream>
#include <filesystem>
#include <vector>
#include <string>

using prectype = double;

// Параметры симуляции
const int particles_count = 200;
prectype sigma = 0.2;
prectype epsilon = 0.002;
const prectype dt = 0.005;
const prectype max_start_velocity = 0.06;
const prectype cube_size = 2.0;
const int step_count = 5000;
const int save_interval = 10; 

struct Vector3 {
    prectype x, y, z;
    Vector3(prectype x = 0, prectype y = 0, prectype z = 0) : x(x), y(y), z(z) {}
    prectype lengthSq() const { return x*x + y*y + z*z; }
    Vector3 operator+(const Vector3& v) const { return {x + v.x, y + v.y, z + v.z}; }
    Vector3 operator-(const Vector3& v) const { return {x - v.x, y - v.y, z - v.z}; }
    Vector3 operator*(prectype s) const { return {x * s, y * s, z * s}; }
};

Vector3 get_delta_pbc(Vector3 pos1, Vector3 pos2) {
    Vector3 dr = pos1 - pos2;
    if (dr.x > cube_size / 2) dr.x -= cube_size; else if (dr.x < -cube_size / 2) dr.x += cube_size;
    if (dr.y > cube_size / 2) dr.y -= cube_size; else if (dr.y < -cube_size / 2) dr.y += cube_size;
    if (dr.z > cube_size / 2) dr.z -= cube_size; else if (dr.z < -cube_size / 2) dr.z += cube_size;
    return dr;
}

struct Particle {
    Vector3 position, shift, velocity, force, force_old;
};

void init_system(std::vector<Particle>& particles) {
    int nSide = std::ceil(std::pow(particles_count, 1.0/3.0));
    prectype spacing = cube_size / nSide;
    int idx = 0;
    Vector3 total_v(0, 0, 0);

    for (int i = 0; i < nSide && idx < particles_count; ++i) {
        for (int j = 0; j < nSide && idx < particles_count; ++j) {
            for (int k = 0; k < nSide && idx < particles_count; ++k) {
                Vector3 p(-cube_size/2 + (i + 0.5)*spacing, -cube_size/2 + (j + 0.5)*spacing, -cube_size/2 + (k + 0.5)*spacing);
                particles[idx].position = p;
                particles[idx].shift = p;
                particles[idx].velocity = Vector3(((prectype)rand()/RAND_MAX-0.5)*2*max_start_velocity, ((prectype)rand()/RAND_MAX-0.5)*2*max_start_velocity, ((prectype)rand()/RAND_MAX-0.5)*2*max_start_velocity);
                total_v = total_v + particles[idx].velocity;
                idx++;
            }
        }
    }
    Vector3 avg_v = total_v * (1.0 / particles_count);
    for (auto& p : particles) p.velocity = p.velocity - avg_v;
}

// Теперь возвращает потенциальную энергию системы
prectype update_forces(std::vector<Particle>& particles) {
    prectype total_pot = 0;
    for (auto& p : particles) p.force = Vector3(0, 0, 0);
    prectype sig6 = std::pow(sigma, 6), sig12 = sig6 * sig6;

    for (int i = 0; i < particles_count; i++) {
        for (int j = i + 1; j < particles_count; j++) {
            Vector3 dr = get_delta_pbc(particles[i].position, particles[j].position);
            prectype r2 = dr.lengthSq();
            // Радиус отсечки для оптимизации и стабильности
            if (r2 < (cube_size * cube_size / 4.0)) {
                prectype r2_inv = 1.0 / r2;
                prectype r6_inv = r2_inv * r2_inv * r2_inv;
                
                // Потенциал: U = 4*eps * ((sig/r)^12 - (sig/r)^6)
                total_pot += 4 * epsilon * (sig12 * r6_inv * r6_inv - sig6 * r6_inv);

                // Сила: F = 24*eps/r^2 * [2*(sig/r)^12 - (sig/r)^6] * vec(r)
                prectype f_scalar = 24 * epsilon * r2_inv * (2 * sig12 * r6_inv * r6_inv - sig6 * r6_inv);
                Vector3 f_vec = dr * f_scalar;
                particles[i].force = particles[i].force + f_vec;
                particles[j].force = particles[j].force - f_vec;
            }
        }
    }
    return total_pot;
}

int main() {
    std::srand(2);
    std::string path = "./simulation_data";
    std::filesystem::create_directories(path);
    
    std::ofstream out_py(path + "/trajectory.txt");
    out_py << particles_count << " " << dt << " " << save_interval << " " << cube_size << "\n";

    std::ofstream out_ovito(path + "/visual.xyz");
    
    // Файл для проверки сохранения энергии
    std::ofstream out_energy(path + "/energy.txt");

    std::vector<Particle> particles(particles_count);
    init_system(particles);
    prectype pot_energy = update_forces(particles);

    for (int step = 0; step <= step_count; step++) {
        // --- Velocity Verlet: Step 1 ---
        for (auto& p : particles) {
            Vector3 dr = p.velocity * dt + p.force * (0.5 * dt * dt);
            p.position = p.position + dr;
            p.shift = p.shift + dr; 

            if (p.position.x > cube_size/2) p.position.x -= cube_size; else if (p.position.x < -cube_size/2) p.position.x += cube_size;
            if (p.position.y > cube_size/2) p.position.y -= cube_size; else if (p.position.y < -cube_size/2) p.position.y += cube_size;
            if (p.position.z > cube_size/2) p.position.z -= cube_size; else if (p.position.z < -cube_size/2) p.position.z += cube_size;
        }

        // --- Velocity Verlet: Step 2 (Forces) ---
        for (auto& p : particles) p.force_old = p.force;
        pot_energy = update_forces(particles);

        // --- Velocity Verlet: Step 3 (Velocities) ---
        prectype kin_energy = 0;
        for (auto& p : particles) {
            p.velocity = p.velocity + (p.force + p.force_old) * (0.5 * dt);
            kin_energy += 0.5 * p.velocity.lengthSq(); // mass = 1
        }
		
// --- Запись данных ---
        if (step % save_interval == 0) {
            out_energy << step * dt << " " << kin_energy << " " << pot_energy << " " << (kin_energy + pot_energy) << "\n";

            for (const auto& p : particles) {
                out_py << p.shift.x << " " << p.shift.y << " " << p.shift.z << " "
                       << p.velocity.x << " " << p.velocity.y << " " << p.velocity.z << "\n";
            }

            out_ovito << particles_count << "\n";
            prectype h = cube_size / 2.0;
            out_ovito << "Lattice=\"" << cube_size << " 0 0 0 " << cube_size << " 0 0 0 " << cube_size << "\" "
                      << "Origin=\"" << -h << " " << -h << " " << -h << "\" "
                      << "Properties=pos:R:3:velo:R:3 Time=" << step * dt << "\n";
            for (const auto& p : particles) {
                out_ovito << p.position.x << " " << p.position.y << " " << p.position.z << " "
                          << p.velocity.x << " " << p.velocity.y << " " << p.velocity.z << "\n";
            }
        }

        if (step % 500 == 0) std::cout << "Step: " << step << " / " << step_count << std::endl;
    }

    return 0;
}