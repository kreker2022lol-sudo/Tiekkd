
#include <SDL2/SDL.h>
#include <SDL2/SDL_ttf.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <random>
#include <sstream>
#include <string>
#include <vector>

// ============================================================
// CONFIGURATION
// ============================================================

// Логический размер: SDL растягивает его на весь экран.
// Ширина подбирается под пропорции экрана в init().
int WINDOW_W = 1270;
constexpr int WINDOW_H = 540;

constexpr int PANEL_W = 400;

constexpr int WORLD_X = 12;
constexpr int WORLD_Y = 40;
int WORLD_W = WINDOW_W - PANEL_W - 24;
constexpr int WORLD_H = 380;

constexpr double PI = 3.14159265358979323846;

constexpr int SUBSTEPS = 20;
constexpr double FRAME_STEP = 1.0 / 120.0;
constexpr double TIME_STEP = FRAME_STEP / SUBSTEPS;              // шагов физики на 1/120 с
constexpr std::size_t MAX_ATOMS = 600;
constexpr double LJ_CUTOFF = 80.0; // более дальний хвост слабого дисперсионного притяжения
constexpr double WALL_RESTITUTION = 0.85;

// Все величины физики здесь условные.
// Координаты — пиксельные единицы.
// Масса, энергия, время и температура — reduced units.


// ============================================================
// ENUMS
// ============================================================

// Значение = атомный номер - 1.
enum ElementType : int {
    ELEMENT_HYDROGEN = 0,
    ELEMENT_CARBON = 5,
    ELEMENT_NITROGEN = 6,
    ELEMENT_OXYGEN = 7,
    ELEMENT_SULFUR = 15,
    ELEMENT_CHLORINE = 16
};

constexpr int ELEMENT_COUNT = 118;

enum MoleculeType {
    MOLECULE_WATER = 0,
    MOLECULE_CARBON_DIOXIDE,
    MOLECULE_OXYGEN,
    MOLECULE_NITROGEN,
    MOLECULE_METHANE,
    MOLECULE_AMMONIA,
    MOLECULE_HYDROGEN,
    MOLECULE_HYDROGEN_CHLORIDE,
    MOLECULE_OZONE,
    MOLECULE_ETHYLENE,
    MOLECULE_BENZENE,
    MOLECULE_HYDROGEN_SULFIDE
};


// ============================================================
// STRUCTURES
// ============================================================

struct Vec2 {
    double x = 0.0;
    double y = 0.0;

    Vec2 operator+(const Vec2& v) const {
        return {x + v.x, y + v.y};
    }

    Vec2 operator-(const Vec2& v) const {
        return {x - v.x, y - v.y};
    }

    Vec2 operator*(double s) const {
        return {x * s, y * s};
    }

    Vec2 operator/(double s) const {
        return {x / s, y / s};
    }

    Vec2& operator+=(const Vec2& v) {
        x += v.x;
        y += v.y;
        return *this;
    }

    Vec2& operator-=(const Vec2& v) {
        x -= v.x;
        y -= v.y;
        return *this;
    }
};

double dot(const Vec2& a, const Vec2& b) {
    return a.x * b.x + a.y * b.y;
}

double lengthSquared(const Vec2& v) {
    return dot(v, v);
}

double length(const Vec2& v) {
    return std::sqrt(lengthSquared(v));
}

Vec2 normalized(const Vec2& v) {
    double l = length(v);

    if (l < 1e-9) {
        return {1.0, 0.0};
    }

    return v / l;
}

struct ElementInfo {
    const char* name;
    double mass;
    double radius;
    double sigma;
    double epsilon;
    SDL_Color color;
};

struct Atom {
    ElementType type = ELEMENT_HYDROGEN;

    Vec2 position;
    Vec2 velocity;
    Vec2 force;

    double mass = 1.0;
    double radius = 5.0;
    int cooldown = 0;  // кадров без новых связей после разрыва
};

struct Bond {
    int a = 0;
    int b = 0;

    double restLength = 20.0;
    double stiffness = 15.0;
    int order = 1;     // 1, 2 или 3
};

// Угловая связь: a-center-c. Угол задаётся в радианах.
struct AngleConstraint {
    int a = 0;
    int center = 0;
    int c = 0;
    double restAngle = 1.5707963267948966;
    double stiffness = 8.0;
};

enum class ParticleType { Photon, GammaRay, Electron, Proton, Neutron };

struct Particle {
    ParticleType type = ParticleType::Photon;
    Vec2 position;
    Vec2 velocity;
    double life = 8.0;       // условное время жизни в симуляции
    double radius = 3.0;
};

struct GraphPoint {
    double temperature = 0.0;
    double energy = 0.0;
};


// ============================================================
// ELEMENT DATA
// ============================================================

const char* const SYMBOLS[ELEMENT_COUNT] = {
    "H", "He", "Li", "Be", "B", "C", "N", "O", "F", "Ne",
    "Na", "Mg", "Al", "Si", "P", "S", "Cl", "Ar", "K", "Ca",
    "Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn",
    "Ga", "Ge", "As", "Se", "Br", "Kr", "Rb", "Sr", "Y", "Zr",
    "Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd", "In", "Sn",
    "Sb", "Te", "I", "Xe", "Cs", "Ba", "La", "Ce", "Pr", "Nd",
    "Pm", "Sm", "Eu", "Gd", "Tb", "Dy", "Ho", "Er", "Tm", "Yb",
    "Lu", "Hf", "Ta", "W", "Re", "Os", "Ir", "Pt", "Au", "Hg",
    "Tl", "Pb", "Bi", "Po", "At", "Rn", "Fr", "Ra", "Ac", "Th",
    "Pa", "U", "Np", "Pu", "Am", "Cm", "Bk", "Cf", "Es", "Fm",
    "Md", "No", "Lr", "Rf", "Db", "Sg", "Bh", "Hs", "Mt", "Ds",
    "Rg", "Cn", "Nh", "Fl", "Mc", "Lv", "Ts", "Og",
};

const double MASSES[ELEMENT_COUNT] = {
    1.008, 4.003, 6.94, 9.012, 10.81, 12.011, 14.007, 15.999, 18.998, 20.180,
    22.990, 24.305, 26.982, 28.085, 30.974, 32.06, 35.45, 39.95, 39.098, 40.078,
    44.956, 47.867, 50.942, 51.996, 54.938, 55.845, 58.933, 58.693, 63.546, 65.38,
    69.723, 72.630, 74.922, 78.971, 79.904, 83.798, 85.468, 87.62, 88.906, 91.224,
    92.906, 95.95, 97, 101.07, 102.91, 106.42, 107.87, 112.41, 114.82, 118.71,
    121.76, 127.60, 126.90, 131.29, 132.91, 137.33, 138.91, 140.12, 140.91, 144.24,
    145, 150.36, 151.96, 157.25, 158.93, 162.50, 164.93, 167.26, 168.93, 173.05,
    174.97, 178.49, 180.95, 183.84, 186.21, 190.23, 192.22, 195.08, 196.97, 200.59,
    204.38, 207.2, 208.98, 209, 210, 222, 223, 226, 227, 232.04,
    231.04, 238.03, 237, 244, 243, 247, 247, 251, 252, 257,
    258, 259, 262, 267, 268, 269, 270, 269, 277, 281,
    282, 285, 286, 290, 290, 293, 294, 294,
};

// Положение в таблице: столбец 0..17, строка 0..9.
// Строки 8 и 9 — лантаноиды и актиноиды.
void tablePosition(int z, int& col, int& row) {
    if (z >= 57 && z <= 71)  { col = z - 55; row = 8; return; }
    if (z >= 89 && z <= 103) { col = z - 87; row = 9; return; }

    if (z <= 2)        { row = 0; col = z == 1 ? 0 : 17; }
    else if (z <= 10)  { row = 1; col = z <= 4 ? z - 3 : z + 7; }
    else if (z <= 18)  { row = 2; col = z <= 12 ? z - 11 : z - 1; }
    else if (z <= 36)  { row = 3; col = z - 19; }
    else if (z <= 54)  { row = 4; col = z - 37; }
    else if (z <= 86)  { row = 5; col = z <= 56 ? z - 55 : z - 69; }
    else               { row = 6; col = z <= 88 ? z - 87 : z - 101; }
}

// Размеры и энергии условные, подобраны для наглядности.
std::vector<ElementInfo> makeElements() {
    std::vector<ElementInfo> result;

    for (int i = 0; i < ELEMENT_COUNT; ++i) {
        int col = 0;
        int row = 0;
        tablePosition(i + 1, col, row);

        int period = row >= 8 ? row - 2 : row + 1;
        double radius = 4.0 + period * 0.8;
        double epsilon = 0.5;
        SDL_Color color{150, 120, 190, 255};

        if (col == 17) {
            color = {60, 170, 190, 255};
            epsilon = 0.2;
        } else if (row >= 8) {
            color = {180, 100, 140, 255};
        } else if (col <= 1) {
            color = {205, 130, 60, 255};
        } else if (col <= 11) {
            color = {110, 130, 170, 255};
        } else {
            color = {90, 165, 110, 255};
        }

        result.push_back(
            {SYMBOLS[i], MASSES[i], radius, radius * 2.4, epsilon, color});
    }

    result[ELEMENT_HYDROGEN] = {"H", 1.0, 4.0, 12.0, 0.35, {235, 240, 255, 255}};
    result[ELEMENT_OXYGEN]   = {"O", 16.0, 7.0, 17.0, 0.80, {235, 65, 65, 255}};
    result[ELEMENT_CARBON]   = {"C", 12.0, 6.5, 16.0, 0.65, {55, 60, 70, 255}};
    result[ELEMENT_NITROGEN] = {"N", 14.0, 6.0, 15.0, 0.70, {70, 120, 245, 255}};

    return result;
}

const std::vector<ElementInfo> ELEMENTS = makeElements();

const ElementInfo& getElement(ElementType type) {
    int index = static_cast<int>(type);

    if (index < 0 || index >= static_cast<int>(ELEMENTS.size())) {
        return ELEMENTS[0];
    }

    return ELEMENTS[index];
}


// ============================================================
// CHEMISTRY (упрощённая модель)
// ============================================================

// Типичная валентность по положению в таблице.
int valenceOf(int type) {
    int col = 0;
    int row = 0;
    tablePosition(type + 1, col, row);

    if (row >= 8) return 3;                        // f-элементы
    if (col == 17) return 0;                       // благородные газы
    if (col == 0 || col == 16) return 1;
    if (col == 1 || col == 15) return 2;
    if (col <= 11) return 2;                       // переходные металлы
    return col == 13 ? 4 : 3;                      // группы 13-15
}

// Примерные энергии связей, кДж/моль. Для прочих пар берётся 300.
double bondEnergy(int a, int b, int order) {
    struct Row { int a, b; double e1, e2, e3; };
    static const Row rows[] = {
        {0, 0, 436, 436, 436}, {0, 5, 413, 413, 413},
        {0, 6, 391, 391, 391}, {0, 7, 463, 463, 463},
        {5, 5, 347, 614, 839}, {5, 6, 305, 615, 891},
        {5, 7, 358, 799, 1072}, {6, 6, 163, 418, 945},
        {6, 7, 201, 607, 607}, {7, 7, 146, 498, 498}
    };

    if (a > b) std::swap(a, b);

    for (const auto& row : rows) {
        if (row.a == a && row.b == b) {
            return order == 1 ? row.e1 : order == 2 ? row.e2 : row.e3;
        }
    }

    return 300.0 * order;
}

// Перевод в условные единицы симуляции.
constexpr double ENERGY_SCALE = 1.0 / 30.0;


// ============================================================
// SIMULATION
// ============================================================

class Simulation {
public:

    std::vector<Atom> atoms;
    std::vector<Bond> bonds;
    std::vector<AngleConstraint> angles;
    std::vector<Particle> particles;

    bool paused = false;
    bool reactionMode = true;
    int externallyDraggedAtom = -1;
    int bondsFormed = 0;
    int bondsBroken = 0;

    double simulationTime = 0.0;
    double targetTemperature = 0.8;

    std::vector<GraphPoint> graph;
    int frameCounter = 0;

    std::mt19937 rng{std::random_device{}()};

    Simulation() {
        reset();
    }

    // --------------------------------------------------------
    // RESET
    // --------------------------------------------------------

    void reset() {
        atoms.clear();
        bonds.clear();
        angles.clear();
        particles.clear();
        graph.clear();

        simulationTime = 0.0;
        externallyDraggedAtom = -1;

        addMolecule(
            MOLECULE_WATER,
            {WORLD_X + WORLD_W * 0.5,
             WORLD_Y + WORLD_H * 0.5}
        );

        addMolecule(
            MOLECULE_OXYGEN,
            {WORLD_X + WORLD_W * 0.3,
             WORLD_Y + WORLD_H * 0.4}
        );

        addMolecule(
            MOLECULE_CARBON_DIOXIDE,
            {WORLD_X + WORLD_W * 0.7,
             WORLD_Y + WORLD_H * 0.6}
        );

        randomizeVelocities();
        calculateForces();
    }

    // Полная очистка поля, графика и настроек.
    void clear() {
        atoms.clear();
        bonds.clear();
        angles.clear();
        particles.clear();
        graph.clear();

        simulationTime = 0.0;
        targetTemperature = 0.8;
        frameCounter = 0;
        externallyDraggedAtom = -1;
        paused = false;
        reactionMode = true;
        bondsFormed = 0;
        bondsBroken = 0;
    }

    // --------------------------------------------------------
    // ADD ATOM
    // --------------------------------------------------------

    int addAtom(ElementType type, Vec2 position) {
        const ElementInfo& info = getElement(type);

        Atom atom;

        atom.type = type;
        atom.position = position;
        atom.velocity = {0.0, 0.0};
        atom.force = {0.0, 0.0};

        atom.mass = info.mass;
        atom.radius = info.radius * 2.0;

        atoms.push_back(atom);

        return static_cast<int>(atoms.size()) - 1;
    }

    // --------------------------------------------------------
    // SUBATOMIC / RADIATION PARTICLES (visualized separately)
    // --------------------------------------------------------

    void spawnParticle(ParticleType type, Vec2 position) {
        if (particles.size() >= 300) return;
        const double speed = (type == ParticleType::GammaRay ||
                              type == ParticleType::Photon) ? 620.0 : 260.0;
        Particle p;
        p.type = type;
        p.position = position;
        p.velocity = {speed, 0.0};
        p.life = (type == ParticleType::GammaRay || type == ParticleType::Photon) ? 2.5 : 7.0;
        p.radius = (type == ParticleType::GammaRay || type == ParticleType::Photon) ? 2.5 : 4.0;
        particles.push_back(p);
    }

    void updateParticles(double dt) {
        for (auto& p : particles) {
            p.position += p.velocity * dt;
            p.life -= dt;
        }
        particles.erase(std::remove_if(particles.begin(), particles.end(), [](const Particle& p) {
            return p.life <= 0.0 || p.position.x < WORLD_X - 30 ||
                   p.position.x > WORLD_X + WORLD_W + 30 ||
                   p.position.y < WORLD_Y - 30 ||
                   p.position.y > WORLD_Y + WORLD_H + 30;
        }), particles.end());
    }

    // --------------------------------------------------------
    // ADD BOND
    // --------------------------------------------------------

    void addBond(
        int a,
        int b,
        double restLength,
        double stiffness = 15.0,
        int order = 1
    ) {
        if (a < 0 || b < 0 ||
            a >= static_cast<int>(atoms.size()) ||
            b >= static_cast<int>(atoms.size())) {
            return;
        }

        bonds.push_back({
            a,
            b,
            restLength,
            stiffness,
            order
        });
    }

    void addAngle(int a, int center, int c, double degrees,
                  double stiffness = 8.0) {
        if (a < 0 || center < 0 || c < 0 ||
            a >= static_cast<int>(atoms.size()) ||
            center >= static_cast<int>(atoms.size()) ||
            c >= static_cast<int>(atoms.size()) ||
            a == center || c == center || a == c) return;
        angles.push_back({a, center, c, degrees * PI / 180.0, stiffness});
    }

    // --------------------------------------------------------
    // CREATE MOLECULE
    // --------------------------------------------------------

    // Возвращает false, если достигнут лимит или место занято.
    bool tryAddMolecule(MoleculeType type, Vec2 center) {
        int requiredAtoms = 3;
        double extent = 30.0;
        switch (type) {
            case MOLECULE_WATER: requiredAtoms = 3; extent = 27.0; break;
            case MOLECULE_CARBON_DIOXIDE: requiredAtoms = 3; extent = 30.0; break;
            case MOLECULE_OXYGEN: case MOLECULE_NITROGEN:
            case MOLECULE_HYDROGEN: requiredAtoms = 2; extent = 20.0; break;
            case MOLECULE_METHANE: requiredAtoms = 5; extent = 30.0; break;
            case MOLECULE_AMMONIA: requiredAtoms = 4; extent = 30.0; break;
            case MOLECULE_HYDROGEN_CHLORIDE: requiredAtoms = 2; extent = 22.0; break;
            case MOLECULE_OZONE: requiredAtoms = 3; extent = 30.0; break;
            case MOLECULE_ETHYLENE: requiredAtoms = 6; extent = 45.0; break;
            case MOLECULE_BENZENE: requiredAtoms = 12; extent = 62.0; break;
            case MOLECULE_HYDROGEN_SULFIDE: requiredAtoms = 3; extent = 30.0; break;
        }
        if (atoms.size() + static_cast<size_t>(requiredAtoms) > MAX_ATOMS) return false;

        // Keep the complete molecule inside the world and away from existing atoms.
        const double margin = extent + 12.0;
        center.x = std::clamp(center.x, WORLD_X + margin,
                              WORLD_X + WORLD_W - margin);
        center.y = std::clamp(center.y, WORLD_Y + margin,
                              WORLD_Y + WORLD_H - margin);

        // Наложение атомов разогнало бы их до огромных скоростей.
        for (const auto& atom : atoms) {
            if (length(atom.position - center) < extent + atom.radius + 8.0) {
                return false;
            }
        }

        const size_t first = atoms.size();
        addMolecule(type, center);

        std::normal_distribution<double> speed(
            0.0, std::sqrt(targetTemperature));

        for (size_t i = first; i < atoms.size(); ++i) {
            double k = 1.0 / std::sqrt(atoms[i].mass);
            atoms[i].velocity = {speed(rng) * k, speed(rng) * k};
        }

        calculateForces();
        return true;
    }

    // Добавляет один атом, если место свободно.
    bool trySpawnAtom(ElementType type, Vec2 position) {
        if (atoms.size() >= MAX_ATOMS) {
            return false;
        }

        const ElementInfo& info = getElement(type);

        const double margin = 20.0;
        position.x = std::clamp(position.x, WORLD_X + margin,
                                WORLD_X + WORLD_W - margin);
        position.y = std::clamp(position.y, WORLD_Y + margin,
                                WORLD_Y + WORLD_H - margin);

        for (const auto& atom : atoms) {
            double minDistance =
                (info.sigma + getElement(atom.type).sigma) * 0.5;

            if (length(atom.position - position) < minDistance) {
                return false;
            }
        }

        std::normal_distribution<double> speed(
            0.0, std::sqrt(targetTemperature / info.mass));

        int index = addAtom(type, position);
        atoms[index].velocity = {speed(rng), speed(rng)};

        calculateForces();
        return true;
    }

    void addMolecule(MoleculeType type, Vec2 center) {
        std::uniform_real_distribution<double> angleDist(0.0, 2.0 * PI);
        const double rotation = angleDist(rng);
        auto rotate = [&](Vec2 p) {
            return Vec2{p.x * std::cos(rotation) - p.y * std::sin(rotation),
                        p.x * std::sin(rotation) + p.y * std::cos(rotation)};
        };
        auto place = [&](ElementType element, Vec2 offset) {
            return addAtom(element, center + rotate(offset));
        };
        auto addRingAngle = [&](const std::vector<int>& ring, double degrees, double k) {
            for (size_t i = 0; i < ring.size(); ++i)
                addAngle(ring[(i + ring.size() - 1) % ring.size()], ring[i],
                         ring[(i + 1) % ring.size()], degrees, k);
        };

        switch (type) {
        case MOLECULE_WATER: {
            int o = place(ELEMENT_OXYGEN, {0, 0});
            int h1 = place(ELEMENT_HYDROGEN, {-20, -16});
            int h2 = place(ELEMENT_HYDROGEN, {20, -16});
            addBond(o, h1, 25.6, 12.0); addBond(o, h2, 25.6, 12.0);
            addAngle(h1, o, h2, 104.5, 12.0);
            break;
        }
        case MOLECULE_CARBON_DIOXIDE: {
            int c = place(ELEMENT_CARBON, {0, 0});
            int o1 = place(ELEMENT_OXYGEN, {-30, 0});
            int o2 = place(ELEMENT_OXYGEN, {30, 0});
            addBond(c, o1, 30.0, 14.0, 2); addBond(c, o2, 30.0, 14.0, 2);
            addAngle(o1, c, o2, 180.0, 10.0);
            break;
        }
        case MOLECULE_OXYGEN: {
            int a = place(ELEMENT_OXYGEN, {-19, 0});
            int b = place(ELEMENT_OXYGEN, {19, 0});
            addBond(a, b, 38.0, 14.0, 2);
            break;
        }
        case MOLECULE_NITROGEN: {
            int a = place(ELEMENT_NITROGEN, {-17, 0});
            int b = place(ELEMENT_NITROGEN, {17, 0});
            addBond(a, b, 34.0, 15.0, 3);
            break;
        }
        case MOLECULE_METHANE: {
            int c = place(ELEMENT_CARBON, {0, 0});
            std::vector<int> h;
            for (int i = 0; i < 4; ++i) {
                const double a = (45.0 + 90.0 * i) * PI / 180.0;
                h.push_back(place(ELEMENT_HYDROGEN, {29.0 * std::cos(a), 29.0 * std::sin(a)}));
                addBond(c, h.back(), 29.0, 10.0);
            }
            for (int i = 0; i < 4; ++i)
                addAngle(h[i], c, h[(i + 1) % 4], 90.0, 5.0);
            addAngle(h[0], c, h[2], 180.0, 4.0);
            addAngle(h[1], c, h[3], 180.0, 4.0);
            break;
        }
        case MOLECULE_AMMONIA: {
            int n = place(ELEMENT_NITROGEN, {0, 0});
            std::vector<int> h;
            for (int i = 0; i < 3; ++i) {
                double a = (-90.0 + 120.0 * i) * PI / 180.0;
                h.push_back(place(ELEMENT_HYDROGEN, {28.0 * std::cos(a), 28.0 * std::sin(a)}));
                addBond(n, h.back(), 28.0, 10.0);
            }
            for (int i = 0; i < 3; ++i)
                addAngle(h[i], n, h[(i + 1) % 3], 107.0, 7.0);
            break;
        }
        case MOLECULE_HYDROGEN: {
            int a = place(ELEMENT_HYDROGEN, {-17, 0});
            int b = place(ELEMENT_HYDROGEN, {17, 0});
            addBond(a, b, 34.0, 12.0);
            break;
        }
        case MOLECULE_HYDROGEN_CHLORIDE: {
            int h = place(ELEMENT_HYDROGEN, {-19, 0});
            int cl = place(ELEMENT_CHLORINE, {19, 0});
            addBond(h, cl, 38.0, 11.0);
            break;
        }
        case MOLECULE_OZONE: {
            int o = place(ELEMENT_OXYGEN, {0, 0});
            int o1 = place(ELEMENT_OXYGEN, {-24, -12});
            int o2 = place(ELEMENT_OXYGEN, {24, -12});
            addBond(o, o1, 27.0, 11.0); addBond(o, o2, 27.0, 11.0);
            addAngle(o1, o, o2, 117.0, 8.0);
            break;
        }
        case MOLECULE_ETHYLENE: {
            int c1 = place(ELEMENT_CARBON, {-19, 0});
            int c2 = place(ELEMENT_CARBON, {19, 0});
            int h1 = place(ELEMENT_HYDROGEN, {-34, -26});
            int h2 = place(ELEMENT_HYDROGEN, {-34, 26});
            int h3 = place(ELEMENT_HYDROGEN, {34, -26});
            int h4 = place(ELEMENT_HYDROGEN, {34, 26});
            addBond(c1, c2, 38.0, 13.0, 2);
            addBond(c1, h1, 34.0, 10.0); addBond(c1, h2, 34.0, 10.0);
            addBond(c2, h3, 34.0, 10.0); addBond(c2, h4, 34.0, 10.0);
            addAngle(h1, c1, c2, 120.0, 6.0);
            addAngle(c2, c1, h2, 120.0, 6.0);
            addAngle(c1, c2, h3, 120.0, 6.0);
            addAngle(h4, c2, c1, 120.0, 6.0);
            break;
        }
        case MOLECULE_BENZENE: {
            // 2D benzene: six carbon atoms on a hexagon, one H per carbon.
            std::vector<int> ring, hydrogens;
            constexpr double rc = 34.0, rh = 59.0;
            for (int i = 0; i < 6; ++i) {
                double a = (static_cast<double>(i) * 60.0 - 90.0) * PI / 180.0;
                ring.push_back(place(ELEMENT_CARBON, {rc * std::cos(a), rc * std::sin(a)}));
                hydrogens.push_back(place(ELEMENT_HYDROGEN, {rh * std::cos(a), rh * std::sin(a)}));
            }
            for (int i = 0; i < 6; ++i) {
                int next = (i + 1) % 6;
                addBond(ring[i], ring[next], 34.0, 12.0, (i % 2 == 0) ? 2 : 1);
                addBond(ring[i], hydrogens[i], 25.0, 9.0);
                addAngle(ring[(i + 5) % 6], ring[i], ring[next], 120.0, 10.0);
                addAngle(hydrogens[i], ring[i], ring[next], 120.0, 7.0);
                addAngle(ring[(i + 5) % 6], ring[i], hydrogens[i], 120.0, 7.0);
            }
            break;
        }
        case MOLECULE_HYDROGEN_SULFIDE: {
            int sulfur = place(ELEMENT_SULFUR, {0, 0});
            int h1 = place(ELEMENT_HYDROGEN, {-22, -13});
            int h2 = place(ELEMENT_HYDROGEN, {22, -13});
            addBond(sulfur, h1, 25.5, 10.0); addBond(sulfur, h2, 25.5, 10.0);
            addAngle(h1, sulfur, h2, 92.0, 6.0);
            break;
        }
        }
    }

    // --------------------------------------------------------
    // RANDOM VELOCITIES
    // --------------------------------------------------------

    void randomizeVelocities() {
        std::normal_distribution<double> distribution(
            0.0,
            std::sqrt(targetTemperature)
        );

        for (auto& atom : atoms) {
            atom.velocity.x =
                distribution(rng) / std::sqrt(atom.mass);

            atom.velocity.y =
                distribution(rng) / std::sqrt(atom.mass);
        }

        removeCenterOfMassMotion();
    }

    void removeCenterOfMassMotion() {
        if (atoms.empty()) {
            return;
        }

        Vec2 momentum{0, 0};
        double totalMass = 0.0;

        for (const auto& atom : atoms) {
            momentum += atom.velocity * atom.mass;
            totalMass += atom.mass;
        }

        if (totalMass <= 0.0) {
            return;
        }

        Vec2 centerVelocity = momentum / totalMass;

        for (auto& atom : atoms) {
            atom.velocity -= centerVelocity;
        }
    }

    // --------------------------------------------------------
    // LENNARD-JONES
    // --------------------------------------------------------

    // Связанные атомы взаимодействуют только через пружину связи.
    bool bonded(int a, int b) const {
        for (const auto& bond : bonds) {
            if ((bond.a == a && bond.b == b) ||
                (bond.a == b && bond.b == a)) {
                return true;
            }
        }
        return false;
    }

    // Force-shifted Lennard-Jones with a finite soft-core continuation.
    // The larger cutoff keeps more of the weak attractive dispersion tail.
    // Potential and force use the same radial model, avoiding a cutoff jump.
    struct LJResult { double potential; double radialForce; };

    static LJResult lennardJones(double r, double sigma, double epsilon) {
        const double rMin = 0.80 * sigma;
        const double rc = LJ_CUTOFF;
        if (r >= rc) return {0.0, 0.0};

        auto raw = [&](double d) {
            const double sr2 = (sigma * sigma) / (d * d);
            const double sr6 = sr2 * sr2 * sr2;
            const double sr12 = sr6 * sr6;
            const double u = 4.0 * epsilon * (sr12 - sr6);
            const double f = 24.0 * epsilon / d * (2.0 * sr12 - sr6);
            return LJResult{u, f};
        };

        const LJResult atCutoff = raw(rc);
        auto shifted = [&](double d) {
            LJResult v = raw(d);
            v.potential = v.potential - atCutoff.potential
                        + (d - rc) * atCutoff.radialForce;
            v.radialForce -= atCutoff.radialForce;
            return v;
        };

        if (r >= rMin) return shifted(r);

        const LJResult edge = shifted(rMin);
        // Linear continuation below rMin: finite force and matching derivative.
        return {edge.potential - edge.radialForce * (r - rMin),
                edge.radialForce};
    }

    template <class Fn>
    void forEachPair(Fn fn) const {
        const double cutoff2 = LJ_CUTOFF * LJ_CUTOFF;
        for (size_t i = 0; i < atoms.size(); ++i) {
            for (size_t j = i + 1; j < atoms.size(); ++j) {
                const Vec2 delta = atoms[j].position - atoms[i].position;
                const double r2 = lengthSquared(delta);
                if (r2 >= cutoff2 || bonded(static_cast<int>(i), static_cast<int>(j)))
                    continue;
                const auto& e1 = getElement(atoms[i].type);
                const auto& e2 = getElement(atoms[j].type);
                const double sigma = 0.5 * (e1.sigma + e2.sigma);
                const double epsilon = std::sqrt(e1.epsilon * e2.epsilon);
                fn(i, j, delta, std::sqrt(std::max(r2, 1e-16)), sigma, epsilon);
            }
        }
    }

    void calculateLennardJonesForces() {
        forEachPair([&](size_t i, size_t j, Vec2 delta, double r,
                        double sigma, double epsilon) {
            const LJResult lj = lennardJones(r, sigma, epsilon);
            if (r < 1e-8) return;
            const Vec2 forceOnI = delta * (-lj.radialForce / r);
            atoms[i].force += forceOnI;
            atoms[j].force -= forceOnI;
        });
    }

    // --------------------------------------------------------
    // BOND FORCES
    // --------------------------------------------------------

    void calculateBondForces() {

        for (const auto& bond : bonds) {

            if (bond.a < 0 || bond.b < 0 ||
                bond.a >= static_cast<int>(atoms.size()) ||
                bond.b >= static_cast<int>(atoms.size())) {
                continue;
            }

            Atom& a = atoms[bond.a];
            Atom& b = atoms[bond.b];

            Vec2 delta = b.position - a.position;

            double distance = length(delta);

            if (distance < 1e-8) {
                continue;
            }

            Vec2 direction = delta / distance;

            double extension =
                distance - bond.restLength;

            // Harmonic potential:
            // U = 1/2 * k * (r - r0)^2

            // При растяжении (extension > 0) атом a тянется к b,
            // а атом b — к a. Знаки здесь уже правильные.
            Vec2 force = direction * (bond.stiffness * extension);
            a.force += force;
            b.force -= force;
        }
    }

    // --------------------------------------------------------
    // ANGLE FORCES
    // --------------------------------------------------------

    static double wrapAngle(double a) {
        while (a > PI) a -= 2.0 * PI;
        while (a < -PI) a += 2.0 * PI;
        return a;
    }

    void calculateAngleForces() {
        auto perpendicular = [](const Vec2& v) { return Vec2{-v.y, v.x}; };
        for (const auto& angle : angles) {
            if (angle.a < 0 || angle.center < 0 || angle.c < 0 ||
                angle.a >= static_cast<int>(atoms.size()) ||
                angle.center >= static_cast<int>(atoms.size()) ||
                angle.c >= static_cast<int>(atoms.size())) continue;
            // If a reaction broke either side bond, this angle is inactive.
            if (!bonded(angle.a, angle.center) || !bonded(angle.center, angle.c)) continue;
            Vec2 u = atoms[angle.a].position - atoms[angle.center].position;
            Vec2 v = atoms[angle.c].position - atoms[angle.center].position;
            double u2 = lengthSquared(u), v2 = lengthSquared(v);
            if (u2 < 1e-10 || v2 < 1e-10) continue;
            double theta = std::atan2(u.x * v.y - u.y * v.x, dot(u, v));
            double error = wrapAngle(theta - angle.restAngle);
            double scale = angle.stiffness * error;
            // U = 1/2*k*(theta-theta0)^2; F = -grad(U).
            Vec2 forceA = perpendicular(u) * (scale / u2);
            Vec2 forceC = perpendicular(v) * (-scale / v2);
            atoms[angle.a].force += forceA;
            atoms[angle.c].force += forceC;
            atoms[angle.center].force -= (forceA + forceC);
        }
    }

    // --------------------------------------------------------
    // REACTIONS
    // --------------------------------------------------------

    std::vector<int> usedValence() const {
        std::vector<int> used(atoms.size(), 0);
        for (const auto& bond : bonds) {
            used[bond.a] += bond.order;
            used[bond.b] += bond.order;
        }
        return used;
    }

    static double restFor(const Atom& a, const Atom& b, int order) {
        // В этой визуальной модели радиусы атомов увеличены в 2 раза.
        // Длина связи должна оставлять видимый промежуток между дисками.
        const double visibleCenterDistance = a.radius + b.radius + 5.0;
        const double orderScale = order == 1 ? 1.0 : order == 2 ? 0.96 : 0.92;
        return visibleCenterDistance * orderScale;
    }

    // Вызывается раз за кадр физики.
    void updateReactions() {
        if (!reactionMode || paused) {
            return;
        }

        bool changed = false;

        for (auto& atom : atoms) {
            if (atom.cooldown > 0) --atom.cooldown;
        }

        // 1. Разрыв: перерастяжение или тепловое движение.
        std::uniform_real_distribution<double> chance(0.0, 1.0);
        const double kT = std::max(0.01, temperature());

        for (size_t i = 0; i < bonds.size();) {
            Bond& bond = bonds[i];
            Atom& a = atoms[bond.a];
            Atom& b = atoms[bond.b];

            // Энергия, нужная, чтобы снять одну ступень кратности.
            double cost = bondEnergy(a.type, b.type, bond.order);
            if (bond.order > 1) {
                cost -= bondEnergy(a.type, b.type, bond.order - 1);
            }

            bool torn = length(b.position - a.position) >
                        bond.restLength * 1.8;
            // Не разрываем связь случайно каждый кадр: это создаёт
            // искусственные скачки энергии и хаотическую перестройку.
            // Тепловой разрыв в этой упрощённой модели отключён.
            (void)chance;
            (void)cost;
            (void)kT;

            if (!torn) {
                ++i;
                continue;
            }

            a.cooldown = b.cooldown = 60;
            ++bondsBroken;
            changed = true;

            if (!torn && bond.order > 1) {
                --bond.order;
                bond.restLength = restFor(a, b, bond.order);
                ++i;
            } else {
                bonds.erase(bonds.begin() + i);
            }
        }

        // 2. Образование: близкие атомы со свободной валентностью.
        std::vector<int> used = usedValence();

        auto isFree = [&](size_t i) {
            return atoms[i].cooldown == 0 &&
                   used[i] < valenceOf(atoms[i].type);
        };

        for (size_t i = 0; i < atoms.size(); ++i) {
            for (size_t j = i + 1; j < atoms.size() && isFree(i); ++j) {
                if (!isFree(j)) continue;

                double rest = restFor(atoms[i], atoms[j], 1);
                double limit = rest * 1.15;

                if (lengthSquared(atoms[j].position - atoms[i].position) >
                        limit * limit ||
                    bonded(static_cast<int>(i), static_cast<int>(j))) {
                    continue;
                }

                addBond(static_cast<int>(i), static_cast<int>(j),
                        rest, 20.0);
                ++used[i];
                ++used[j];
                ++bondsFormed;
                changed = true;
            }
        }

        // Оставшуюся валентность тратим на кратные связи.
        for (auto& bond : bonds) {
            while (bond.order < 3 && isFree(bond.a) && isFree(bond.b)) {
                ++bond.order;
                ++used[bond.a];
                ++used[bond.b];
                bond.restLength =
                    restFor(atoms[bond.a], atoms[bond.b], bond.order);
                ++bondsFormed;
                changed = true;
            }
        }

        if (changed) {
            calculateForces();
        }
    }

    // Формулы всех частиц на поле, например {"H2O": 2, "O2": 1}.
    std::map<std::string, int> molecules() const {
        std::vector<int> parent(atoms.size());
        for (size_t i = 0; i < parent.size(); ++i) {
            parent[i] = static_cast<int>(i);
        }

        auto root = [&](int i) {
            while (parent[i] != i) i = parent[i] = parent[parent[i]];
            return i;
        };

        for (const auto& bond : bonds) {
            parent[root(bond.a)] = root(bond.b);
        }

        std::map<int, std::map<std::string, int>> groups;
        for (size_t i = 0; i < atoms.size(); ++i) {
            ++groups[root(static_cast<int>(i))][SYMBOLS[atoms[i].type]];
        }

        std::map<std::string, int> result;
        for (auto& group : groups) {
            auto& parts = group.second;
            std::string formula;

            auto append = [&](const std::string& symbol, int n) {
                formula += symbol;
                if (n > 1) formula += std::to_string(n);
            };

            // Порядок Хилла: C, H, затем по алфавиту.
            if (parts.count("C")) {
                for (const char* symbol : {"C", "H"}) {
                    if (parts.count(symbol)) {
                        append(symbol, parts[symbol]);
                        parts.erase(symbol);
                    }
                }
            }

            for (const auto& part : parts) {
                append(part.first, part.second);
            }

            ++result[formula];
        }

        return result;
    }

    // --------------------------------------------------------
    // CALCULATE ALL FORCES
    // --------------------------------------------------------

    void calculateForces() {

        for (auto& atom : atoms) {
            atom.force = {0, 0};
        }

        calculateLennardJonesForces();
        calculateBondForces();
        calculateAngleForces();
    }

    // --------------------------------------------------------
    // WALL COLLISIONS
    // --------------------------------------------------------

    void handleWalls() {

        const double left = WORLD_X + 8;
        const double right = WORLD_X + WORLD_W - 8;

        const double top = WORLD_Y + 8;
        const double bottom = WORLD_Y + WORLD_H - 8;

        for (auto& atom : atoms) {

            double r = atom.radius;

            if (atom.position.x - r < left) {
                atom.position.x = left + r;

                if (atom.velocity.x < 0) {
                    atom.velocity.x *= -WALL_RESTITUTION;
                }
            }

            if (atom.position.x + r > right) {
                atom.position.x = right - r;

                if (atom.velocity.x > 0) {
                    atom.velocity.x *= -WALL_RESTITUTION;
                }
            }

            if (atom.position.y - r < top) {
                atom.position.y = top + r;

                if (atom.velocity.y < 0) {
                    atom.velocity.y *= -WALL_RESTITUTION;
                }
            }

            if (atom.position.y + r > bottom) {
                atom.position.y = bottom - r;

                if (atom.velocity.y > 0) {
                    atom.velocity.y *= -WALL_RESTITUTION;
                }
            }
        }
    }

    // --------------------------------------------------------
    // VELOCITY VERLET INTEGRATOR
    // --------------------------------------------------------

    void step() {

        if (paused) {
            return;
        }

        if (atoms.empty()) {
            return;
        }

        // Силы уже посчитаны в конце прошлого шага
        // (а также после reset, load и добавления молекулы).

        // First half of velocity update and position update.
        for (size_t i = 0; i < atoms.size(); ++i) {
            auto& atom = atoms[i];
            if (static_cast<int>(i) == externallyDraggedAtom) {
                atom.velocity = {0.0, 0.0};
                continue;
            }
            Vec2 acceleration = atom.force / atom.mass;
            atom.velocity += acceleration * (0.5 * TIME_STEP);
            atom.position += atom.velocity * TIME_STEP;
        }

        handleWalls();

        calculateForces();

        // Second half of velocity update.
        for (size_t i = 0; i < atoms.size(); ++i) {
            auto& atom = atoms[i];
            if (static_cast<int>(i) == externallyDraggedAtom) {
                atom.velocity = {0.0, 0.0};
                continue;
            }
            Vec2 acceleration = atom.force / atom.mass;
            atom.velocity += acceleration * (0.5 * TIME_STEP);
        }

        updateParticles(TIME_STEP);
        simulationTime += TIME_STEP;
    }

    // --------------------------------------------------------
    // TEMPERATURE
    // --------------------------------------------------------

    double temperature() const {

        if (atoms.empty()) {
            return 0.0;
        }

        double kineticEnergy = 0.0;

        for (const auto& atom : atoms) {
            kineticEnergy +=
                0.5 * atom.mass *
                lengthSquared(atom.velocity);
        }

        // Two dimensions: approximately 2 degrees of freedom
        // per unconstrained particle.
        //
        // This is a reduced-unit temperature estimate.
        double degreesOfFreedom =
            std::max(1.0, 2.0 * atoms.size() - 2.0);

        return 2.0 * kineticEnergy / degreesOfFreedom;
    }

    // --------------------------------------------------------
    // KINETIC ENERGY
    // --------------------------------------------------------

    double kineticEnergy() const {

        double energy = 0.0;

        for (const auto& atom : atoms) {
            energy +=
                0.5 * atom.mass *
                lengthSquared(atom.velocity);
        }

        return energy;
    }

    // --------------------------------------------------------
    // POTENTIAL ENERGY
    // --------------------------------------------------------

    double potentialEnergy() const {

        double energy = 0.0;

        // Та же force-shifted модель, что используется при расчёте сил.
        forEachPair([&](size_t, size_t, Vec2, double r,
                        double sigma, double epsilon) {
            energy += lennardJones(r, sigma, epsilon).potential;
        });

        // Harmonic bond potential.
        for (const auto& bond : bonds) {

            if (bond.a < 0 || bond.b < 0 ||
                bond.a >= static_cast<int>(atoms.size()) ||
                bond.b >= static_cast<int>(atoms.size())) {
                continue;
            }

            double r = length(
                atoms[bond.b].position -
                atoms[bond.a].position
            );

            double extension = r - bond.restLength;

            energy +=
                0.5 * bond.stiffness *
                extension * extension;

            // Образование связи выделяет энергию.
            energy -= ENERGY_SCALE * bondEnergy(
                atoms[bond.a].type, atoms[bond.b].type, bond.order);
        }

        for (const auto& angle : angles) {
            if (angle.a < 0 || angle.center < 0 || angle.c < 0 ||
                angle.a >= static_cast<int>(atoms.size()) ||
                angle.center >= static_cast<int>(atoms.size()) ||
                angle.c >= static_cast<int>(atoms.size()) ||
                !bonded(angle.a, angle.center) || !bonded(angle.center, angle.c)) continue;
            Vec2 u = atoms[angle.a].position - atoms[angle.center].position;
            Vec2 v = atoms[angle.c].position - atoms[angle.center].position;
            if (lengthSquared(u) < 1e-10 || lengthSquared(v) < 1e-10) continue;
            double theta = std::atan2(u.x * v.y - u.y * v.x, dot(u, v));
            double error = wrapAngle(theta - angle.restAngle);
            energy += 0.5 * angle.stiffness * error * error;
        }

        return energy;
    }

    double totalEnergy() const {
        return kineticEnergy() + potentialEnergy();
    }

    // --------------------------------------------------------
    // GRAPH
    // --------------------------------------------------------

    void updateGraph() {

        if (atoms.empty()) {
            return;
        }

        ++frameCounter;

        if (frameCounter % 8 != 0) {
            return;
        }

        graph.push_back({
            temperature(),
            totalEnergy()
        });

        if (graph.size() > 180) {
            graph.erase(graph.begin());
        }
    }

    // --------------------------------------------------------
    // THERMOSTAT
    // --------------------------------------------------------

    void applyThermostat() {

        if (atoms.empty()) {
            return;
        }

        double current = temperature();

        if (current < 1e-8) {
            randomizeVelocities();
            return;
        }

        double factor = std::sqrt(
            targetTemperature / current
        );

        // Weak thermostat: only a small adjustment each call.
        factor = 1.0 + (factor - 1.0) * 0.02;

        for (auto& atom : atoms) {
            atom.velocity = atom.velocity * factor;
        }
    }

    // --------------------------------------------------------
    // SAVE
    // --------------------------------------------------------

    bool save(const std::string& filename) const {

        std::ofstream file(filename);

        if (!file) {
            return false;
        }

        file << "CHEMPHYSICS 5\n";

        file << std::setprecision(17);

        file << atoms.size() << "\n";
        file << bonds.size() << "\n";
        file << angles.size() << "\n";

        file << targetTemperature << "\n";
        file << simulationTime << "\n";

        for (const auto& atom : atoms) {

            file
                << static_cast<int>(atom.type) << " "
                << atom.position.x << " "
                << atom.position.y << " "
                << atom.velocity.x << " "
                << atom.velocity.y << "\n";
        }

        for (const auto& bond : bonds) {
            file << bond.a << " " << bond.b << " " << bond.restLength << " "
                 << bond.stiffness << " " << bond.order << "\n";
        }
        for (const auto& angle : angles) {
            file << angle.a << " " << angle.center << " " << angle.c << " "
                 << angle.restAngle << " " << angle.stiffness << "\n";
        }
        return static_cast<bool>(file);
    }

    // --------------------------------------------------------
    // LOAD
    // --------------------------------------------------------

    bool load(const std::string& filename) {

        std::ifstream file(filename);

        if (!file) {
            return false;
        }

        std::string magic;
        int version = 0;

        file >> magic >> version;

        if (magic != "CHEMPHYSICS" || (version < 2 || version > 5)) {
            return false;
        }

        size_t atomCount = 0;
        size_t bondCount = 0;
        size_t angleCount = 0;

        double loadedTemperature = 0.0;
        double loadedTime = 0.0;

        file >> atomCount;
        file >> bondCount;
        if (version >= 5) file >> angleCount;

        file >> loadedTemperature;
        file >> loadedTime;

        if (!file ||
            atomCount > MAX_ATOMS ||
            bondCount > 20000 || angleCount > 20000 ||
            loadedTemperature < 0.0 ||
            loadedTemperature > 100000.0) {
            return false;
        }

        std::vector<Atom> newAtoms;
        std::vector<Bond> newBonds;
        std::vector<AngleConstraint> newAngles;

        newAtoms.reserve(atomCount);
        newBonds.reserve(bondCount);
        newAngles.reserve(angleCount);

        for (size_t i = 0; i < atomCount; ++i) {

            int type = 0;

            Atom atom;

            file
                >> type
                >> atom.position.x
                >> atom.position.y
                >> atom.velocity.x
                >> atom.velocity.y;

            // В старых сохранениях порядок был H, O, C, N.
            if (file && version == 2) {
                const int old[] = {ELEMENT_HYDROGEN, ELEMENT_OXYGEN,
                                   ELEMENT_CARBON, ELEMENT_NITROGEN};
                type = (type >= 0 && type < 4) ? old[type] : -1;
            }

            if (!file || type < 0 || type >= ELEMENT_COUNT ||
                !std::isfinite(atom.position.x) || !std::isfinite(atom.position.y) ||
                !std::isfinite(atom.velocity.x) || !std::isfinite(atom.velocity.y)) {
                return false;
            }

            atom.type = static_cast<ElementType>(type);

            const auto& info = getElement(atom.type);

            atom.mass = info.mass;
            atom.radius = info.radius * 2.0;

            newAtoms.push_back(atom);
        }

        for (size_t i = 0; i < bondCount; ++i) {

            Bond bond;

            file
                >> bond.a
                >> bond.b
                >> bond.restLength
                >> bond.stiffness;

            if (version >= 4) {
                file >> bond.order;
            }

            if (!file ||
                bond.a < 0 ||
                bond.b < 0 ||
                bond.a >= static_cast<int>(atomCount) ||
                bond.b >= static_cast<int>(atomCount) ||
                bond.a == bond.b ||
                bond.order < 1 || bond.order > 3 ||
                bond.restLength <= 0.0 ||
                bond.stiffness < 0.0) {
                return false;
            }

            newBonds.push_back(bond);
        }
        for (size_t i = 0; i < angleCount; ++i) {
            AngleConstraint angle;
            file >> angle.a >> angle.center >> angle.c >> angle.restAngle >> angle.stiffness;
            if (!file || angle.a < 0 || angle.center < 0 || angle.c < 0 ||
                angle.a >= static_cast<int>(atomCount) ||
                angle.center >= static_cast<int>(atomCount) ||
                angle.c >= static_cast<int>(atomCount) ||
                angle.a == angle.center || angle.c == angle.center || angle.a == angle.c ||
                !std::isfinite(angle.restAngle) || !std::isfinite(angle.stiffness) ||
                angle.stiffness < 0.0) return false;
            newAngles.push_back(angle);
        }

        if (!file) {
            return false;
        }

        atoms = std::move(newAtoms);
        bonds = std::move(newBonds);
        angles = std::move(newAngles);

        targetTemperature = loadedTemperature;
        simulationTime = loadedTime;

        graph.clear();
        calculateForces();

        return true;
    }

    // --------------------------------------------------------
    // MOLECULE NAMES
    // --------------------------------------------------------

    static std::string moleculeName(MoleculeType type) {

        switch (type) {

            case MOLECULE_WATER:
                return "H2O";

            case MOLECULE_CARBON_DIOXIDE:
                return "CO2";

            case MOLECULE_OXYGEN:
                return "O2";

            case MOLECULE_NITROGEN:
                return "N2";

            case MOLECULE_METHANE: return "CH4";
            case MOLECULE_AMMONIA: return "NH3";
            case MOLECULE_HYDROGEN: return "H2";
            case MOLECULE_HYDROGEN_CHLORIDE: return "HCl";
            case MOLECULE_OZONE: return "O3";
            case MOLECULE_ETHYLENE: return "C2H4";
            case MOLECULE_BENZENE: return "C6H6";
            case MOLECULE_HYDROGEN_SULFIDE: return "H2S";
        }

        return "Unknown";
    }
};


// ============================================================
// USER INTERFACE
// ============================================================

class Interface {
public:

    SDL_Renderer* renderer = nullptr;
    TTF_Font* font = nullptr;
    TTF_Font* smallFont = nullptr;

    Simulation* simulation = nullptr;

    SDL_Color background{18, 22, 31, 255};
    SDL_Color panelColor{27, 33, 45, 255};
    SDL_Color textColor{225, 232, 245, 255};
    SDL_Color mutedColor{140, 153, 175, 255};
    SDL_Color accent{70, 145, 255, 255};
    SDL_Color green{75, 210, 145, 255};
    SDL_Color red{240, 85, 85, 255};

    MoleculeType selectedMolecule = MOLECULE_WATER;

    struct Button {
        SDL_Rect rect;
        std::string text;
        int id = 0;
    };

    std::vector<Button> buttons;

    bool showAtoms = false;
    int selectedElement = -1;  // -1: добавляются молекулы
    double simulationSpeed = 15.0;
    bool speedSliderDragging = false;
    int selectedParticle = 0;
    bool particleMode = false;
    bool draggingAtom = false;
    int draggedAtom = -1;
    Vec2 pointerPosition{};
    Vec2 dragStart{};
    Vec2 lastPointer{};
    Uint32 lastPointerTicks = 0;
    double dragVelocityX = 0.0;
    double dragVelocityY = 0.0;

    Interface(
        SDL_Renderer* r,
        Simulation* sim,
        TTF_Font* f,
        TTF_Font* sf
    ) {
        renderer = r;
        simulation = sim;
        font = f;
        smallFont = sf;

        buildLayout();
    }

    void buildLayout() {

        buttons.clear();

        const int left = WINDOW_W - PANEL_W + 10;
        const int width = 186;
        const int right = left + width + 8;
        const int height = 42;
        const int step = 47;
        const int top = 58;

        const char* molecules[] = {
            "Water  H2O",
            "CO2",
            "Oxygen  O2",
            "Nitrogen  N2",
            "Methane  CH4"
        };

        for (int i = 0; i < 5; ++i) {
            buttons.push_back(
                {{left, top + i * step, width, height},
                 molecules[i], 100 + i});
        }

        buttons.push_back(
            {{left, top + 5 * step, width, height}, "More: NH3", 10});
        buttons.push_back(
            {{left, top + 6 * step, width, height}, "Atoms", 8});
        buttons.push_back(
            {{left, top + 7 * step, width, height}, "Particle: Photon", 9});

        const char* controls[] = {
            "Pause / Resume",
            "Reset",
            "Save",
            "Load",
            "Reactions",
            "Temperature +",
            "Temperature -"
        };

        for (int i = 0; i < 7; ++i) {
            buttons.push_back(
                {{right, top + i * step, width, height},
                 controls[i], 1 + i});
        }
    }

    // --------------------------------------------------------
    // DRAW RECTANGLE
    // --------------------------------------------------------

    void fillRect(SDL_Rect rect, SDL_Color color) {

        SDL_SetRenderDrawColor(
            renderer,
            color.r,
            color.g,
            color.b,
            color.a
        );

        SDL_RenderFillRect(renderer, &rect);
    }

    void drawRect(SDL_Rect rect, SDL_Color color) {

        SDL_SetRenderDrawColor(
            renderer,
            color.r,
            color.g,
            color.b,
            color.a
        );

        SDL_RenderDrawRect(renderer, &rect);
    }

    // --------------------------------------------------------
    // TEXT
    // --------------------------------------------------------

    void drawText(
        const std::string& text,
        int x,
        int y,
        SDL_Color color,
        TTF_Font* selectedFont = nullptr
    ) {

        if (!selectedFont) {
            selectedFont = font;
        }

        if (!selectedFont) {
            return;
        }

        SDL_Surface* surface = TTF_RenderUTF8_Blended(
            selectedFont,
            text.c_str(),
            color
        );

        if (!surface) {
            return;
        }

        SDL_Texture* texture =
            SDL_CreateTextureFromSurface(renderer, surface);

        if (texture) {

            SDL_Rect destination{
                x,
                y,
                surface->w,
                surface->h
            };

            SDL_RenderCopy(
                renderer,
                texture,
                nullptr,
                &destination
            );

            SDL_DestroyTexture(texture);
        }

        SDL_FreeSurface(surface);
    }

    // --------------------------------------------------------
    // CIRCLE
    // --------------------------------------------------------

    void drawCircle(
        int centerX,
        int centerY,
        int radius,
        SDL_Color color
    ) {

        SDL_SetRenderDrawColor(
            renderer,
            color.r,
            color.g,
            color.b,
            color.a
        );

        for (int y = -radius; y <= radius; ++y) {
            int half = static_cast<int>(
                std::sqrt(static_cast<double>(radius * radius - y * y)));

            SDL_RenderDrawLine(
                renderer,
                centerX - half, centerY + y,
                centerX + half, centerY + y);
        }
    }

    // --------------------------------------------------------
    // WORLD
    // --------------------------------------------------------

    void drawWorld() {

        SDL_Rect world{
            WORLD_X,
            WORLD_Y,
            WORLD_W,
            WORLD_H
        };

        fillRect(world, {12, 17, 26, 255});

        drawRect(world, {75, 95, 125, 255});

        // Grid.
        SDL_SetRenderDrawColor(
            renderer,
            34,
            43,
            59,
            255
        );

        for (int x = WORLD_X + 30;
             x < WORLD_X + WORLD_W;
             x += 30) {

            SDL_RenderDrawLine(
                renderer,
                x,
                WORLD_Y,
                x,
                WORLD_Y + WORLD_H
            );
        }

        for (int y = WORLD_Y + 30;
             y < WORLD_Y + WORLD_H;
             y += 30) {

            SDL_RenderDrawLine(
                renderer,
                WORLD_X,
                y,
                WORLD_X + WORLD_W,
                y
            );
        }

        // Bonds.
        for (const auto& bond : simulation->bonds) {

            if (bond.a < 0 || bond.b < 0 ||
                bond.a >= static_cast<int>(simulation->atoms.size()) ||
                bond.b >= static_cast<int>(simulation->atoms.size())) {
                continue;
            }

            const auto& a = simulation->atoms[bond.a];
            const auto& b = simulation->atoms[bond.b];

            SDL_SetRenderDrawColor(
                renderer,
                175,
                190,
                215,
                255
            );

            // Двойные и тройные связи — параллельные линии.
            Vec2 dir = normalized(b.position - a.position);
            Vec2 side{-dir.y, dir.x};

            for (int k = 0; k < bond.order; ++k) {
                Vec2 shift = side * ((k - (bond.order - 1) * 0.5) * 4.0);
                // Рисуем только видимый участок связи между поверхностями атомов.
                Vec2 from = a.position + dir * a.radius + shift;
                Vec2 to = b.position - dir * b.radius + shift;
                if (dot(to - from, dir) <= 0.0) continue;

                SDL_RenderDrawLine(
                    renderer,
                    static_cast<int>(from.x), static_cast<int>(from.y),
                    static_cast<int>(to.x), static_cast<int>(to.y));
            }
        }

        // Atoms.
        for (const auto& atom : simulation->atoms) {

            const auto& info = getElement(atom.type);

            int x = static_cast<int>(atom.position.x);
            int y = static_cast<int>(atom.position.y);
            int radius = static_cast<int>(atom.radius);

            drawCircle(
                x,
                y,
                radius + 2,
                {10, 12, 18, 255}
            );

            drawCircle(
                x,
                y,
                radius,
                info.color
            );

            drawCircle(
                x - radius / 3,
                y - radius / 3,
                std::max(1, radius / 4),
                {255, 255, 255, 150}
            );
        }

        // Radiation and subatomic particles are illustrative tracers,
        // not constituents or full quantum/relativistic simulations.
        for (const auto& p : simulation->particles) {
            SDL_Color c{245, 220, 80, 255};
            switch (p.type) {
                case ParticleType::Photon: c = {255, 240, 110, 255}; break;
                case ParticleType::GammaRay: c = {255, 90, 220, 255}; break;
                case ParticleType::Electron: c = {80, 190, 255, 255}; break;
                case ParticleType::Proton: c = {255, 100, 90, 255}; break;
                case ParticleType::Neutron: c = {190, 195, 210, 255}; break;
            }
            int px = static_cast<int>(p.position.x);
            int py = static_cast<int>(p.position.y);
            if (p.type == ParticleType::Photon || p.type == ParticleType::GammaRay) {
                SDL_SetRenderDrawColor(renderer, c.r, c.g, c.b, c.a);
                SDL_RenderDrawLine(renderer, px - 12, py, px + 12, py);
                SDL_RenderDrawLine(renderer, px - 9, py - 3, px + 9, py + 3);
            }
            drawCircle(px, py, static_cast<int>(p.radius), c);
        }
    }

    // --------------------------------------------------------
    // GRAPH
    // --------------------------------------------------------

    void drawGraph() {

        int x = WORLD_X;
        int y = WORLD_Y + WORLD_H + 8;

        int width = WORLD_W;
        int height = 104;

        SDL_Rect graphRect{
            x,
            y,
            width,
            height
        };

        fillRect(
            graphRect,
            {23, 29, 41, 255}
        );

        drawRect(
            graphRect,
            {65, 80, 105, 255}
        );

        drawText(
            "History",
            x + 10,
            y + 7,
            textColor,
            smallFont
        );

        if (simulation->graph.size() < 2) {
            return;
        }

        double maxTemperature = 1.0;
        double minEnergy = simulation->graph.front().energy;
        double maxEnergy = minEnergy;

        for (const auto& point : simulation->graph) {
            maxTemperature = std::max(
                maxTemperature,
                point.temperature
            );

            minEnergy = std::min(minEnergy, point.energy);
            maxEnergy = std::max(maxEnergy, point.energy);
        }

        double energyRange = std::max(1.0, maxEnergy - minEnergy);

        int graphTop = y + 34;
        int graphBottom = y + height - 12;

        int graphHeight = graphBottom - graphTop;

        auto drawSeries = [&](bool energy) {

            SDL_Color color = energy
                ? green
                : accent;

            SDL_SetRenderDrawColor(
                renderer,
                color.r,
                color.g,
                color.b,
                color.a
            );

            for (size_t i = 1;
                 i < simulation->graph.size();
                 ++i) {

                const auto& p1 = simulation->graph[i - 1];
                const auto& p2 = simulation->graph[i];

                double v1 = energy
                    ? (p1.energy - minEnergy) / energyRange
                    : p1.temperature / maxTemperature;

                double v2 = energy
                    ? (p2.energy - minEnergy) / energyRange
                    : p2.temperature / maxTemperature;

                int x1 = x + 10 +
                    static_cast<int>(
                        (i - 1) * (width - 20) /
                        (simulation->graph.size() - 1)
                    );

                int x2 = x + 10 +
                    static_cast<int>(
                        i * (width - 20) /
                        (simulation->graph.size() - 1)
                    );

                int y1 = graphBottom -
                    static_cast<int>(v1 * graphHeight);

                int y2 = graphBottom -
                    static_cast<int>(v2 * graphHeight);

                SDL_RenderDrawLine(
                    renderer,
                    x1, y1,
                    x2, y2
                );
            }
        };

        drawSeries(false);
        drawSeries(true);

        drawText(
            "Blue: temp.",
            x + width - 290,
            y + 6,
            accent,
            smallFont
        );

        drawText(
            "Green: energy",
            x + width - 120,
            y + 6,
            green,
            smallFont
        );
    }

    // --------------------------------------------------------
    // BUTTONS
    // --------------------------------------------------------

    void drawButtons() {

        for (const auto& button : buttons) {

            SDL_Color color = {
                42,
                51,
                68,
                255
            };

            if (button.id >= 100 &&
                button.id < 100 + 5) {

                if (selectedElement < 0 &&
                    static_cast<int>(selectedMolecule) ==
                    button.id - 100) {

                    color = accent;
                }
            }

            if (button.id == 1 &&
                simulation->paused) {

                color = green;
            }

            if (button.id == 5 &&
                simulation->reactionMode) {

                color = green;
            }

            if (button.id == 10) color = accent;
            if (button.id == 8 && (showAtoms || selectedElement >= 0)) {
                color = accent;
            }

            fillRect(button.rect, color);

            drawRect(
                button.rect,
                {80, 100, 130, 255}
            );

            std::string label = button.text;
            if (button.id == 8 && selectedElement >= 0)
                label = std::string("Atom: ") + SYMBOLS[selectedElement];
            if (button.id == 10) {
                int current = static_cast<int>(selectedMolecule);
                int firstExtra = static_cast<int>(MOLECULE_AMMONIA);
                int lastExtra = static_cast<int>(MOLECULE_HYDROGEN_SULFIDE);
                int next = (current < firstExtra || current >= lastExtra) ? firstExtra : current + 1;
                label = "More: " + Simulation::moleculeName(static_cast<MoleculeType>(next));
            }
            if (button.id == 9) {
                static const char* particleNames[] = {"Photon", "Gamma ray", "Electron", "Proton", "Neutron"};
                label = std::string(particleMode ? "Particle: " : "Add: ") + particleNames[selectedParticle];
                if (particleMode) color = accent;
            }
            drawText(
                label,
                button.rect.x + 10,
                button.rect.y + 15,
                textColor,
                smallFont
            );
        }
    }

    // --------------------------------------------------------
    // ATOM TABLE
    // --------------------------------------------------------

    // Общая геометрия для отрисовки и касаний.
    SDL_Rect elementCell(int index) const {
        int col = 0;
        int row = 0;
        tablePosition(index + 1, col, row);

        const int cellW = (WINDOW_W - 20) / 18;
        const int cellH = 48;
        const int gap = row >= 8 ? 10 : 0;

        return {10 + col * cellW, 44 + row * cellH + gap,
                cellW - 3, cellH - 3};
    }

    void drawAtomTable() {
        fillRect({0, 0, WINDOW_W, WINDOW_H}, background);

        drawText("Choose an element (tap outside to close)",
                 10, 10, textColor, smallFont);

        for (int i = 0; i < ELEMENT_COUNT; ++i) {
            SDL_Rect cell = elementCell(i);
            SDL_Color color = ELEMENTS[i].color;

            // Затемняем фон, чтобы белый текст читался.
            fillRect(cell, {static_cast<Uint8>(color.r / 2),
                            static_cast<Uint8>(color.g / 2),
                            static_cast<Uint8>(color.b / 2), 255});

            drawRect(cell, i == selectedElement ? textColor : color);

            drawText(SYMBOLS[i], cell.x + 8, cell.y + 11,
                     textColor, smallFont);
        }
    }

    // --------------------------------------------------------
    // PANEL
    // --------------------------------------------------------

    void drawPanel() {

        int x = WINDOW_W - PANEL_W;

        fillRect(
            {x, 0, PANEL_W, WINDOW_H},
            panelColor
        );

        drawText("CHEMPHYSICS", x + 10, 18, textColor);

        drawButtons();

        // Simulation speed slider (1.0x .. 15.0x).
        const int sx = x + 14, sy = 492, sw = PANEL_W - 28;
        drawText("Speed: " + std::to_string(static_cast<int>(simulationSpeed * 10) / 10.0) + "x",
                 sx, sy - 20, textColor, smallFont);
        fillRect({sx, sy, sw, 8}, {65, 76, 96, 255});
        const double t = (simulationSpeed - 1.0) / 14.0;
        const int knobX = sx + static_cast<int>(std::clamp(t, 0.0, 1.0) * sw);
        drawCircle(knobX, sy + 4, 9, accent);

        int infoY = 525;

        std::ostringstream temp;
        temp << std::fixed
             << std::setprecision(3)
             << simulation->temperature();

        std::ostringstream energy;
        energy << std::fixed
               << std::setprecision(2)
               << simulation->totalEnergy();

        drawText(
            "Atoms: " + std::to_string(simulation->atoms.size()) +
            "   T: " + temp.str() + "   E: " + energy.str(),
            x + 10, infoY, textColor, smallFont);
    }

    // --------------------------------------------------------
    // HEADER
    // --------------------------------------------------------

    void drawHeader() {

        std::string line =
            "+" + std::to_string(simulation->bondsFormed) +
            " / -" + std::to_string(simulation->bondsBroken) + "   ";

        for (const auto& item : simulation->molecules()) {
            std::string part =
                item.first + " x" + std::to_string(item.second) + "   ";

            if (line.size() + part.size() > 75) {
                line += "...";
                break;
            }

            line += part;
        }

        drawText(line, WORLD_X, 9, mutedColor, smallFont);
    }

    // --------------------------------------------------------
    // FULL DRAW
    // --------------------------------------------------------

    void draw() {

        SDL_SetRenderDrawColor(
            renderer,
            background.r,
            background.g,
            background.b,
            background.a
        );

        SDL_RenderClear(renderer);

        drawHeader();
        drawWorld();
        drawGraph();
        drawPanel();

        if (showAtoms) {
            drawAtomTable();
        }

        SDL_RenderPresent(renderer);
    }

    // --------------------------------------------------------
    // BUTTON ACTION
    // --------------------------------------------------------

    void handleButton(int id) {

        if (id >= 100 && id < 105) {

            selectedMolecule =
                static_cast<MoleculeType>(id - 100);
            selectedElement = -1;
            particleMode = false;

            return;
        }

        switch (id) {

            case 10: {
                const int firstExtra = static_cast<int>(MOLECULE_AMMONIA);
                const int lastExtra = static_cast<int>(MOLECULE_HYDROGEN_SULFIDE);
                int current = static_cast<int>(selectedMolecule);
                selectedMolecule = static_cast<MoleculeType>(
                    current < firstExtra || current >= lastExtra ? firstExtra : current + 1);
                selectedElement = -1;
                particleMode = false;
                break;
            }
            case 8:
                showAtoms = !showAtoms;
                particleMode = false;
                break;
            case 9:
                selectedParticle = (selectedParticle + 1) % 5;
                selectedElement = -1;
                particleMode = true;
                break;

            case 1:
                simulation->paused =
                    !simulation->paused;
                break;

            case 2:
                simulation->clear();
                break;

            case 3:
                if (!simulation->save("chemphysics_save.txt")) {
                    std::cerr << "Save failed\n";
                }
                break;

            case 4:
                if (!simulation->load("chemphysics_save.txt")) {
                    std::cerr << "Load failed\n";
                }
                break;

            case 5:
                simulation->reactionMode =
                    !simulation->reactionMode;
                break;

            case 6:
                simulation->targetTemperature *= 1.25;
                simulation->targetTemperature =
                    std::min(
                        simulation->targetTemperature,
                        100.0
                    );
                break;

            case 7:
                simulation->targetTemperature *= 0.8;
                simulation->targetTemperature =
                    std::max(
                        simulation->targetTemperature,
                        0.01
                    );
                break;
        }
    }

    // --------------------------------------------------------
    // MOUSE
    // --------------------------------------------------------

    int hitAtom(int mouseX, int mouseY) const {
        int best = -1;
        double bestD2 = 1e30;
        for (int i = 0; i < static_cast<int>(simulation->atoms.size()); ++i) {
            const auto& a = simulation->atoms[i];
            double d2 = lengthSquared(a.position - Vec2{static_cast<double>(mouseX), static_cast<double>(mouseY)});
            double r = a.radius + 10.0;
            if (d2 <= r * r && d2 < bestD2) { best = i; bestD2 = d2; }
        }
        return best;
    }

    void beginPointer(int mouseX, int mouseY) {
        pointerPosition = {static_cast<double>(mouseX), static_cast<double>(mouseY)};
        if (showAtoms) { handleMouse(mouseX, mouseY); return; }
        const int panelX = WINDOW_W - PANEL_W;
        if (mouseX >= panelX) {
            // Slider touch/mouse handling.
            const int sx = panelX + 14, sy = 492, sw = PANEL_W - 28;
            if (mouseY >= sy - 12 && mouseY <= sy + 20 && mouseX >= sx && mouseX <= sx + sw) {
                speedSliderDragging = true;
                simulationSpeed = 1.0 + 14.0 * std::clamp((mouseX - sx) / static_cast<double>(sw), 0.0, 1.0);
                return;
            }
            handleMouse(mouseX, mouseY);
            return;
        }
        if (mouseX >= WORLD_X && mouseX <= WORLD_X + WORLD_W &&
            mouseY >= WORLD_Y && mouseY <= WORLD_Y + WORLD_H) {
            int index = hitAtom(mouseX, mouseY);
            if (index >= 0) {
                draggingAtom = true;
                draggedAtom = index;
                simulation->externallyDraggedAtom = index;
                dragStart = pointerPosition;
                lastPointer = pointerPosition;
                lastPointerTicks = SDL_GetTicks();
                simulation->atoms[index].velocity = {0.0, 0.0};
                return;
            }
            if (selectedElement >= 0) {
                simulation->trySpawnAtom(static_cast<ElementType>(selectedElement), pointerPosition);
            } else if (particleMode) {
                simulation->spawnParticle(static_cast<ParticleType>(selectedParticle), pointerPosition);
            } else {
                simulation->tryAddMolecule(selectedMolecule, pointerPosition);
            }
        }
    }

    void movePointer(int mouseX, int mouseY) {
        pointerPosition = {static_cast<double>(mouseX), static_cast<double>(mouseY)};
        if (speedSliderDragging) {
            const int sx = WINDOW_W - PANEL_W + 14, sw = PANEL_W - 28;
            simulationSpeed = 1.0 + 14.0 * std::clamp((mouseX - sx) / static_cast<double>(sw), 0.0, 1.0);
        }
        if (draggingAtom && draggedAtom >= 0 && draggedAtom < static_cast<int>(simulation->atoms.size())) {
            auto& atom = simulation->atoms[draggedAtom];
            atom.position.x = std::clamp(pointerPosition.x, static_cast<double>(WORLD_X) + atom.radius,
                                         static_cast<double>(WORLD_X + WORLD_W) - atom.radius);
            atom.position.y = std::clamp(pointerPosition.y, static_cast<double>(WORLD_Y) + atom.radius,
                                         static_cast<double>(WORLD_Y + WORLD_H) - atom.radius);
            Uint32 now = SDL_GetTicks();
            double dt = std::max(0.001, (now - lastPointerTicks) / 1000.0);
            dragVelocityX = (pointerPosition.x - lastPointer.x) / dt;
            dragVelocityY = (pointerPosition.y - lastPointer.y) / dt;
            lastPointer = pointerPosition;
            lastPointerTicks = now;
            simulation->calculateForces();
        }
    }

    void endPointer() {
        speedSliderDragging = false;
        if (draggingAtom && draggedAtom >= 0 && draggedAtom < static_cast<int>(simulation->atoms.size())) {
            auto& atom = simulation->atoms[draggedAtom];
            // Convert the release flick into a bounded initial velocity.
            const double scale = 0.35;
            atom.velocity = {std::clamp(dragVelocityX * scale, -700.0, 700.0),
                             std::clamp(dragVelocityY * scale, -700.0, 700.0)};
            simulation->calculateForces();
        }
        draggingAtom = false;
        draggedAtom = -1;
        simulation->externallyDraggedAtom = -1;
        dragVelocityX = dragVelocityY = 0.0;
    }

    void handleMouse(int mouseX, int mouseY) {
        if (showAtoms) {
            const SDL_Point point{mouseX, mouseY};
            for (int i = 0; i < ELEMENT_COUNT; ++i) {
                const SDL_Rect cell = elementCell(i);
                if (SDL_PointInRect(&point, &cell)) { selectedElement = i; particleMode = false; break; }
            }
            showAtoms = false;
            return;
        }
        for (const auto& button : buttons) {
            if (mouseX >= button.rect.x && mouseX <= button.rect.x + button.rect.w &&
                mouseY >= button.rect.y && mouseY <= button.rect.y + button.rect.h) {
                handleButton(button.id);
                return;
            }
        }
    }

};


// ============================================================
// APPLICATION
// ============================================================

class Application {
public:

    SDL_Window* window = nullptr;
    SDL_Renderer* renderer = nullptr;

    TTF_Font* font = nullptr;
    TTF_Font* smallFont = nullptr;

    Simulation simulation;
    Interface* ui = nullptr;

    bool running = true;

    // --------------------------------------------------------
    // INITIALIZATION
    // --------------------------------------------------------

    bool init() {

        if (SDL_Init(SDL_INIT_VIDEO) != 0) {
            std::cerr << SDL_GetError() << "\n";
            return false;
        }

        if (TTF_Init() != 0) {
            std::cerr << TTF_GetError() << "\n";
            return false;
        }

        SDL_SetHint(SDL_HINT_ORIENTATIONS, "LandscapeLeft LandscapeRight");
        SDL_SetHint(SDL_HINT_RENDER_SCALE_QUALITY, "1");
        // Avoid duplicate mouse events synthesized from touchscreen input.
        SDL_SetHint(SDL_HINT_TOUCH_MOUSE_EVENTS, "0");

        window = SDL_CreateWindow(
            "ChemPhysics",
            SDL_WINDOWPOS_CENTERED,
            SDL_WINDOWPOS_CENTERED,
            WINDOW_W,
            WINDOW_H,
            SDL_WINDOW_SHOWN | SDL_WINDOW_FULLSCREEN_DESKTOP
        );

        if (!window) {
            std::cerr << SDL_GetError() << "\n";
            return false;
        }

        renderer = SDL_CreateRenderer(
            window,
            -1,
            SDL_RENDERER_ACCELERATED |
            SDL_RENDERER_PRESENTVSYNC
        );

        if (!renderer) {

            renderer = SDL_CreateRenderer(
                window,
                -1,
                SDL_RENDERER_SOFTWARE
            );
        }

        if (!renderer) {
            std::cerr << SDL_GetError() << "\n";
            return false;
        }

        // Без этого прозрачность бликов на атомах не работает.
        SDL_SetRenderDrawBlendMode(renderer, SDL_BLENDMODE_BLEND);

        int screenW = 0;
        int screenH = 0;

        if (SDL_GetRendererOutputSize(renderer, &screenW, &screenH) == 0 &&
            screenW > 0 && screenH > 0) {
            WINDOW_W = std::clamp(WINDOW_H * screenW / screenH, 1000, 1400);
            WORLD_W = WINDOW_W - PANEL_W - 24;
        }

        // Масштабирует картинку и пересчитывает координаты касаний.
        SDL_RenderSetLogicalSize(renderer, WINDOW_W, WINDOW_H);

        // Расставить молекулы под новую ширину поля.
        simulation.reset();

        // Try common font paths.
        const char* fontPaths[] = {
            "assets/DejaVuSans.ttf",
            "DejaVuSans.ttf",
            "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf",
            "/system/fonts/Roboto-Regular.ttf"
        };

        for (const char* path : fontPaths) {

            font = TTF_OpenFont(path, 24);

            if (font) {
                break;
            }
        }

        for (const char* path : fontPaths) {

            smallFont = TTF_OpenFont(path, 18);

            if (smallFont) {
                break;
            }
        }

        if (!font || !smallFont) {
            std::cerr
                << "Font not found. Put DejaVuSans.ttf "
                << "next to the executable or in assets/.\n";

            return false;
        }

        ui = new Interface(
            renderer,
            &simulation,
            font,
            smallFont
        );

        return true;
    }

    // --------------------------------------------------------
    // EVENT HANDLING
    // --------------------------------------------------------

    void handleEvents() {

        SDL_Event event;

        while (SDL_PollEvent(&event)) {

            if (event.type == SDL_QUIT) {
                running = false;
            }

            if (event.type == SDL_KEYDOWN && !event.key.repeat) {

                switch (event.key.keysym.sym) {

                    case SDLK_ESCAPE:
                        running = false;
                        break;

                    case SDLK_SPACE:
                        simulation.paused =
                            !simulation.paused;
                        break;

                    case SDLK_r:
                        simulation.clear();
                        break;

                    case SDLK_s:
                        simulation.save("chemphysics_save.txt");
                        break;

                    case SDLK_l:
                        simulation.load("chemphysics_save.txt");
                        break;

                    case SDLK_1:
                        ui->selectedMolecule =
                            MOLECULE_WATER;
                        ui->selectedElement = -1;
                        break;

                    case SDLK_2:
                        ui->selectedMolecule =
                            MOLECULE_CARBON_DIOXIDE;
                        ui->selectedElement = -1;
                        break;

                    case SDLK_3:
                        ui->selectedMolecule =
                            MOLECULE_OXYGEN;
                        ui->selectedElement = -1;
                        break;

                    case SDLK_4:
                        ui->selectedMolecule =
                            MOLECULE_NITROGEN;
                        ui->selectedElement = -1;
                        break;

                    case SDLK_5:
                        ui->selectedMolecule =
                            MOLECULE_METHANE;
                        ui->selectedElement = -1;
                        break;
                }
            }

            if (event.type == SDL_MOUSEBUTTONDOWN && event.button.button == SDL_BUTTON_LEFT) {
                ui->beginPointer(event.button.x, event.button.y);
            }
            if (event.type == SDL_MOUSEMOTION && (event.motion.state & SDL_BUTTON_LMASK)) {
                ui->movePointer(event.motion.x, event.motion.y);
            }
            if (event.type == SDL_MOUSEBUTTONUP && event.button.button == SDL_BUTTON_LEFT) {
                ui->endPointer();
            }
            // SDL_FINGER coordinates are normalized to the physical window.
            // Convert through SDL's logical-size viewport so touch and mouse
            // use the same coordinate space (fixes horizontal drift on phones).
            if (event.type == SDL_FINGERDOWN || event.type == SDL_FINGERMOTION) {
                int windowW = 0, windowH = 0;
                SDL_GetWindowSize(window, &windowW, &windowH);
                float logicalX = 0.0f, logicalY = 0.0f;
                const int windowX = static_cast<int>(std::lround(event.tfinger.x * windowW));
                const int windowY = static_cast<int>(std::lround(event.tfinger.y * windowH));
                SDL_RenderWindowToLogical(renderer, windowX, windowY, &logicalX, &logicalY);
                if (event.type == SDL_FINGERDOWN)
                    ui->beginPointer(static_cast<int>(std::lround(logicalX)),
                                     static_cast<int>(std::lround(logicalY)));
                else
                    ui->movePointer(static_cast<int>(std::lround(logicalX)),
                                    static_cast<int>(std::lround(logicalY)));
            }
            if (event.type == SDL_FINGERUP) ui->endPointer();
        }
    }

    // --------------------------------------------------------
    // MAIN LOOP
    // --------------------------------------------------------

    void run() {

        Uint64 previous = SDL_GetPerformanceCounter();

        double accumulator = 0.0;

        while (running) {

            Uint64 current = SDL_GetPerformanceCounter();

            double frameTime =
                static_cast<double>(current - previous) /
                SDL_GetPerformanceFrequency();

            previous = current;

            // Prevent a large catch-up after window stalls.
            frameTime = std::min(frameTime, 0.05);

            accumulator += frameTime * ui->simulationSpeed;

            handleEvents();

            // Fixed-step simulation.
            const double fixedFrameStep = FRAME_STEP;

            while (accumulator >= fixedFrameStep) {

                if (!simulation.paused) {

                    // Several small physics steps per frame.
                    for (int i = 0; i < SUBSTEPS; ++i) {
                        simulation.step();
                    }

                    simulation.updateGraph();
                    simulation.updateReactions();
                    simulation.applyThermostat();
                }

                accumulator -= fixedFrameStep;
            }

            ui->draw();
        }
    }

    // --------------------------------------------------------
    // CLEANUP
    // --------------------------------------------------------

    void cleanup() {

        delete ui;
        ui = nullptr;

        if (font) {
            TTF_CloseFont(font);
        }

        if (smallFont) {
            TTF_CloseFont(smallFont);
        }

        if (renderer) {
            SDL_DestroyRenderer(renderer);
        }

        if (window) {
            SDL_DestroyWindow(window);
        }

        TTF_Quit();
        SDL_Quit();
    }
};


// ============================================================
// MAIN
// ============================================================

int main(int argc, char* argv[]) {

    (void)argc;
    (void)argv;

    Application app;

    if (!app.init()) {
        app.cleanup();
        return 1;
    }

    app.run();
    app.cleanup();

    return 0;
}
