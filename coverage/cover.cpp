// Integer subdivision of complete bicubic Hermite cells of a TIFXYZ surface.
// The Python front end supplies raw planes; this worker never loads native plugins.
#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

using Z = __int128_t;
using Index = std::array<int, 3>; // X,Y,Z
using Point = std::array<Z, 3>;
using Net = std::array<Point, 16>; // row-major, u = column, v = row
constexpr Z base = Z(72) << 24;   // accommodates 1/8 derivatives and 1/9 mixed control offsets
constexpr int exact_depth = 13;
constexpr int edge = 32;
constexpr int block_size = edge * edge * edge;
enum : unsigned char { HIT = 1, PENDING = 2, SAMPLE = 4 };

static int integer(const char* text) {
    size_t end;
    int value = std::stoi(text, &end);
    if (text[end] || value < 0 || value > 10000000)
        throw std::runtime_error("integer argument out of range");
    return value;
}

struct Grid {
    int width, height;
    std::vector<std::array<int64_t,3>> p;

    explicit Grid(int level) {
        uint32_t wh[2]{};
        if (!std::cin.read(reinterpret_cast<char*>(wh), sizeof(wh)) ||
            wh[0] < 2 || wh[1] < 2 || uint64_t(wh[0]) * wh[1] > 10000000)
            throw std::runtime_error("bad plane dimensions");
        width = int(wh[0]);
        height = int(wh[1]);
        p.resize(size_t(width) * height);
        std::vector<float> plane(p.size());
        for (int a=0; a<3; ++a) {
            if (!std::cin.read(reinterpret_cast<char*>(plane.data()), plane.size()*sizeof(float)))
                throw std::runtime_error("short plane");
            for (size_t i=0; i<plane.size(); ++i) {
                double value = std::ldexp(double(plane[i]), 24-level);
                if (!std::isfinite(value) || value < 0) {
                    p[i][0] = -1;
                } else if (value > double(uint64_t(1)<<40) || std::floor(value) != value) {
                    throw std::runtime_error("coordinate outside exact domain [0,65536] in 2^-24 units");
                } else {
                    p[i][a] = int64_t(value)*72;
                }
            }
        }
    }

    bool valid(int x, int y) const {
        return x >= 0 && x < width && y >= 0 && y < height && p[y*width+x][0] >= 0;
    }
    bool cell(int x, int y) const {
        return valid(x,y) && valid(x+1,y) && valid(x,y+1) && valid(x+1,y+1);
    }
    // Nearest valid neighbour in each direction, or the vertex itself at a gap.
    // The derivative is centred when both neighbours are valid.
    template<class F> Z slope(int x, int y, int dx, int dy, F f) const {
        const int l = valid(x-dx, y-dy), r = valid(x+dx, y+dy);
        if (!(l+r)) return 0;
        return (f(x+r*dx, y+r*dy)-f(x-l*dx, y-l*dy))/(l+r);
    }
    Net controls(int x, int y) const {
        Net b{};
        for (int by : {0,1}) for (int bx : {0,1}) for (int a=0; a<3; ++a) {
            auto pos = [&](int u, int v) -> Z { return p[v*width+u][a]; };
            auto du = [&](int u, int v) { return slope(u,v,1,0,pos); };
            auto dv = [&](int u, int v) { return slope(u,v,0,1,pos); };
            const int i=x+bx, j=y+by, su=1-2*bx, sv=1-2*by;
            // Each corner of a valid cell has at least one neighbour on each axis.
            const Z twist = (slope(i,j,0,1,du) + slope(i,j,1,0,dv))/2;
            const Z q = pos(i,j), u = su*du(i,j)/3, v = sv*dv(i,j)/3;
            const int k=12*by+3*bx;
            b[k][a] = q;
            b[k+su][a] = q+u;
            b[k+4*sv][a] = q+v;
            b[k+su+4*sv][a] = q+u+v+su*sv*twist/9;
        }
        return b;
    }

    // Exact ceil(rate * maximum valid edge length) in each direction.
    int divisions(int x0,int y0,int x1,int y1,int dx,int dy,int rate) const {
        Z longest2=0;
        for (int y=y0; y<=y1-dy; ++y) for (int x=x0; x<=x1-dx; ++x) {
            if (!valid(x,y) || !valid(x+dx,y+dy)) continue;
            Z d2=0;
            for (int a=0; a<3; ++a) {
                Z d=p[y*width+x][a]-p[(y+dy)*width+x+dx][a];
                d2 += d*d;
            }
            longest2 = std::max(longest2,d2);
        }
        int n=1;
        while (n<=4096 && Z(n)*n*base*base < Z(rate)*rate*longest2) ++n;
        if (n>4096) throw std::runtime_error("uniform reference exceeds 4096 steps per axis");
        return n;
    }
};

// At a midpoint the cubic Bernstein coefficients have common denominator 8.
// Child numerators are multiplied by 8 along each of the two axes.
static void split(const Net& src, Net& low, Net& high, int stride, bool fixed) {
    for (int i=0; i<4; ++i) {
        int j = i * (5-stride), k=j+stride, l=k+stride, m=l+stride;
        for (int axis=0; axis<3; ++axis) {
            Z a=src[j][axis], b=src[k][axis], c=src[l][axis], d=src[m][axis];
            if (fixed) {
                // C++20 signed >> rounds down. Keep denominator fixed after
                // depth 13. Each of three averages adds <= 1/2 unit of error.
                const Z ab=(a+b)>>1, bc=(b+c)>>1, cd=(c+d)>>1;
                const Z abc=(ab+bc)>>1, bcd=(bc+cd)>>1;
                low[j][axis]=a;
                low[k][axis]=ab;
                low[l][axis]=abc;
                low[m][axis]=high[j][axis]=(abc+bcd)>>1;
                high[k][axis]=bcd;
                high[l][axis]=cd;
                high[m][axis]=d;
                continue;
            }
            Z ab=a+b, bc=b+c, cd=c+d;
            low[j][axis]=8*a;
            low[k][axis]=4*ab;
            low[l][axis]=2*(ab+bc);
            low[m][axis]=high[j][axis]=ab+2*bc+cd;
            high[k][axis]=2*(bc+cd);
            high[l][axis]=4*cd;
            high[m][axis]=8*d;
        }
    }
}

struct Labels {
    // Three bit planes per active cube. For a native-resolution sheet the
    // enclosing dense volume can be >1 TB even though most cubes are empty.
    using Row = std::array<uint32_t,3>;
    using Block = std::array<Row,edge*edge>;
    struct Flag {
        Row& row;
        uint32_t bit;
        operator unsigned char() const {
            return bool(row[0]&bit) + 2*bool(row[1]&bit) + 4*bool(row[2]&bit);
        }
        void operator|=(unsigned char flag) {
            row[flag==HIT?0:flag==PENDING?1:2]|=bit;
        }
    };
    std::map<Index,Block> blocks;
    Index key{-1,-1,-1};
    Block* cache=nullptr;
    Flag at(Index p) {
        const Index b{p[0]/edge,p[1]/edge,p[2]/edge};
        if (b!=key) {
            cache=&blocks[b];
            if (blocks.size()*sizeof(Block)>256u*1024*1024)
                throw std::runtime_error("label storage >256 MiB: choose a smaller region");
            key=b;
        }
        return {(*cache)[p[2]%edge*edge+p[1]%edge],uint32_t(1)<<(p[0]%edge)};
    }
    // Count axial 2x2 checkerboards. Anchor each on its occupied upper pixel;
    // this counts either diagonal once, including across sparse-block edges.
    std::array<int64_t,2> diagonals() const {
        std::array<int64_t,2> counts{};
        for (const auto& [b,block] : blocks) {
            const Block* rows[2][3]{};
            for (int dy=0; dy<2; ++dy) for (int dx=-1; dx<=1; ++dx) {
                auto it=blocks.find({b[0]+dx,b[1]+dy,b[2]});
                if (it!=blocks.end()) rows[dy][dx+1]=&it->second;
            }
            for (int z=0; z<edge; ++z) for (int y=0; y<edge; ++y)
            for (int i=0; i<2; ++i) {
                const int plane=i*2;
                uint32_t a=block[z*edge+y][plane];
                if (!a) continue;
                auto row_bits=[&](int xblock,int next) -> uint32_t {
                    const Block* ptr=rows[(y+next)/edge][xblock+1];
                    return ptr ? (*ptr)[z*edge+(y+next)%edge][plane] : 0;
                };
                uint32_t below=row_bits(0,1);
                uint32_t top_only=a&~below;
                uint32_t right=(below>>1)|(row_bits(1,1)<<31);
                uint32_t left=(below<<1)|(row_bits(-1,1)>>31);
                uint32_t ar=(a>>1)|(row_bits(1,0)<<31);
                uint32_t al=(a<<1)|(row_bits(-1,0)>>31);
                counts[i]+=std::popcount(top_only & right & ~ar);
                counts[i]+=std::popcount(top_only & left & ~al);
            }
        }
        return counts;
    }
    void dump(const char* path) const {
        std::ofstream out(path,std::ios::binary);
        std::array<unsigned char,block_size> unpacked;
        for (const auto& [k,b] : blocks) {
            out.write(reinterpret_cast<const char*>(k.data()),3*sizeof(int));
            for (int i=0; i<edge*edge; ++i) for (int x=0; x<edge; ++x) {
                uint32_t mask=uint32_t(1)<<x;
                unpacked[i*edge+x]=bool(b[i][0]&mask) + 2*bool(b[i][1]&mask) + 4*bool(b[i][2]&mask);
            }
            out.write(reinterpret_cast<const char*>(unpacked.data()),block_size);
        }
        out.close();
        if (!out) throw std::runtime_error("could not write label blocks");
    }
};

// A single additional separating axis is often enough to rule out boxes that
// graze the coordinate bounds. Only the choice of this direction is floating
// point: ANY bounded integer vector is sound, including the zero vector.
struct Slab {
    Index origin{}, n{};
    Z small=0, large=0, unit=0;
    void init(const Net& p, Index low, Z scale, Z slack) {
        unit=scale;
        origin=low;
        double u[3], v[3], w[3], maxabs=0;
        for (int a=0; a<3; ++a) {
            u[a]=double(p[3][a]-p[0][a]);
            v[a]=double(p[12][a]-p[0][a]);
        }
        for (int a=0; a<3; ++a) {
            int i=(a+1)%3, j=(a+2)%3;
            w[a]=u[i]*v[j]-v[i]*u[j];
            maxabs=std::max(maxabs,std::abs(w[a]));
        }
        if (maxabs==0) return;
        Z radius=0;
        for (int a=0; a<3; ++a) {
            n[a]=int(std::round(4096*(w[a]/maxabs)));
            radius += Z(std::abs(n[a]))*(scale/2+slack);
        }
        bool first=true;
        for (const Point& r:p) {
            Z d=0;
            for (int a=0; a<3; ++a) d += (r[a]-scale*origin[a])*n[a];
            if (first || d<small) small=d;
            if (first || d>large) large=d;
            first=false;
        }
        small-=radius;
        large+=radius;
    }
    bool overlaps(Index q) const {
        Z d=0;
        for (int a=0; a<3; ++a) d+=Z(q[a]-origin[a])*n[a];
        d*=unit;
        // At equality, the half-open voxel cannot attain its projected max
        // if a coefficient is positive (or its min if one is negative).
        if (d==small && (n[0]>0 || n[1]>0 || n[2]>0)) return false;
        if (d==large && (n[0]<0 || n[1]<0 || n[2]<0)) return false;
        return small<=d && d<=large;
    }
};

struct Witness {
    int x,y,u,v,den;
    Index voxel;
};

struct Cover {
    const Grid& g;
    Index shape;
    int limit;
    Labels labels;
    int col=0,row=0;
    int64_t cells=0, nodes=0, sampled=0, misses=0;
    std::mt19937_64 random{20261229};
    std::vector<Witness> examples;
    Cover(const Grid& grid, Index size, int depth) : g(grid), shape(size), limit(depth) {}

    // base * 64^depth = 9 * 2^(27+6*depth). Only nonnegative inputs here.
    static int index(Z val,int depth) {
        const int b=27+6*std::min(depth,exact_depth);
        return int((val+((Z(9)<<b)/2)) >> b)/9;
    }
    void mark(const Point& p,int u,int v,int depth,Z slack) {
        const int den=1<<depth;
        if ((u==den && col+2<g.width) || (v==den && row+2<g.height)) return;
        Index voxel;
        for (int a=0; a<3; ++a) {
            if (p[a]<0) return;
            voxel[a]=index(p[a],depth);
            if (voxel[a]>=shape[a] || (slack && index(p[a]+slack,depth)!=voxel[a])) return;
        }
        auto f=labels.at(voxel);
        if (!(f & (HIT|SAMPLE))) {
            // Uniform reservoir over unique newly witnessed voxels.
            ++misses;
            const uint64_t i=misses<=32 ? misses-1 : random()%uint64_t(misses);
            if (i<32) {
                if (examples.size()<=i) examples.resize(i+1);
                examples[i]={col,row,u,v,den,voxel};
            }
        }
        f|=HIT;
    }

    void walk(const Net& p,int u,int v,int depth) {
        if (++nodes > 250000000) throw std::runtime_error("safety limit: reduce depth or crop");
        Point lo=p[0], hi=p[0];
        for (const auto& r:p) for (int a=0; a<3; ++a) {
            lo[a]=std::min(lo[a],r[a]);
            hi[a]=std::max(hi[a],r[a]);
        }
        Index left,right;
        bool tiny=true;
        const Z scale=base<<(6*std::min(depth,exact_depth));
        const Z slack=3*std::max(0,depth-exact_depth);
        for (int a=0; a<3; ++a) {
            hi[a]+=slack;
            if (hi[a]<0) return;
            left[a]=index(std::max(lo[a],Z(0)),depth);
            if (left[a]>=shape[a]) return;
            const int max_index=index(hi[a],depth);
            right[a]=std::min(shape[a]-1,max_index);
            tiny &= lo[a]>=0 && max_index-left[a]<=1;
        }
        mark(p[0],u,v,depth,slack);
        if (tiny && left==right) return;
        mark(p[3],u+1,v,depth,slack);
        mark(p[12],u,v+1,depth,slack);
        mark(p[15],u+1,v+1,depth,slack);
        if (tiny || depth==limit) {
            Slab plane;
            bool prepared=false, split_needed=false;
            if (depth==limit && int64_t(right[0]-left[0]+1)*(right[1]-left[1]+1)*
                                   (right[2]-left[2]+1)>1000000)
                throw std::runtime_error("unresolved box too large: increase depth or inspect geometry");
            for (int z=left[2]; z<=right[2] && !split_needed; ++z)
            for (int y=left[1]; y<=right[1] && !split_needed; ++y)
            for (int x=left[0]; x<=right[0]; ++x) {
                const Index q{x,y,z};
                auto f=labels.at(q);
                if (f & HIT) continue;
                if (tiny) {
                    if (!prepared) { plane.init(p,left,scale,slack); prepared=true; }
                    if (!plane.overlaps(q)) continue;
                }
                if (depth==limit) f|=PENDING;
                else { split_needed=true; break; }
            }
            if (!split_needed) return;
        }
        Net halves[2], q[2];
        split(p,halves[0],halves[1],1,depth>=exact_depth);
        for (int i=0; i<2; ++i) {
            split(halves[i],q[0],q[1],4,depth>=exact_depth);
            for (int j=0; j<2; ++j) walk(q[j],u*2+i,v*2+j,depth+1);
        }
    }

    // Independent uniform reference. Exact rational Bernstein evaluation,
    // without invoking the organizer's software or using the adaptive result.
    static std::array<Z,4> weights(int i,int steps) {
        Z a=steps-i,b=i;
        return {a*a*a,3*a*a*b,3*a*b*b,b*b*b};
    }
    void uniform(const Net& root,int nu,int nv) {
        Z denominator=base*Z(nu)*nu*nu*nv*nv*nv;
        int stop_u=nu+(col+2==g.width), stop_v=nv+(row+2==g.height);
        sampled+=int64_t(stop_u)*stop_v;
        if (sampled>500000000) throw std::runtime_error("uniform reference >500M points; reduce region or omit comparison");
        for (int j=0; j<stop_v; ++j) {
            std::array<Point,4> line{};
            const auto vw=weights(j,nv);
            for (int i=0; i<4; ++i) for (int k=0; k<4; ++k)
                for (int a=0; a<3; ++a) line[i][a]+=root[k*4+i][a]*vw[k];
            for (int i=0; i<stop_u; ++i) {
                auto uw=weights(i,nu);
                Index q{};
                bool inside=true;
                for (int a=0; a<3; ++a) {
                    Z value=0;
                    for (int k=0; k<4; ++k) value+=uw[k]*line[k][a];
                    if (value<0) { inside=false; break; }
                    q[a]=int((value+denominator/2)/denominator);
                    if (q[a]>=shape[a]) { inside=false; break; }
                }
                if (inside) labels.at(q)|=SAMPLE;
            }
        }
    }
    void report(int nu,int nv) const {
        int64_t h=0, q=0, maybe=0, q_pending=0;
        for (const auto& entry:labels.blocks) for (const auto& bits:entry.second) {
            h+=std::popcount(bits[0]);
            maybe+=std::popcount(bits[1]&~bits[0]);
            q+=std::popcount(bits[2]);
            q_pending+=std::popcount(bits[2]&~bits[0]);
            if (bits[2]&~(bits[0]|bits[1])) throw std::logic_error("uniform hit excluded by bounds");
        }
        if (h-q+q_pending!=misses) throw std::logic_error("new-hit count inconsistent");
        auto diag=labels.diagonals();
        std::cout<<"{\"cells\":"<<cells<<",\"nodes\":"<<nodes<<",\"blocks\":"<<labels.blocks.size()
                 <<",\"steps_uv\":["<<nu<<','<<nv<<"],\"sample_queries\":"<<sampled
                 <<",\"uniform\":"<<q<<",\"hit\":"<<h<<",\"uncertain\":"<<maybe
                 <<",\"axial_diagonals_hit\":"<<diag[0]<<",\"axial_diagonals_uniform\":"<<diag[1]
                 <<",\"uniform_only\":"<<q_pending<<",\"witness_only\":"<<misses<<",\"examples\":[";
        bool first=true;
        for (const auto& w:examples) {
            if (!first) std::cout<<',';
            first=false;
            std::cout<<'['<<w.x<<','<<w.y<<','<<w.u<<','<<w.v<<','<<w.den;
            for (int a:w.voxel) std::cout<<','<<a;
            std::cout<<']';
        }
        std::cout<<"]}\n";
    }
};

int main(int argc,char** argv) try {
    static_assert(sizeof(int)==4 && sizeof(float)==4);
    if (argc!=13) throw std::runtime_error("use the Python front end");
    Index shape{integer(argv[1]),integer(argv[2]),integer(argv[3])};
    const int level=integer(argv[4]), depth=integer(argv[5]), rate=integer(argv[6]);
    const int x0=integer(argv[7]), y0=integer(argv[8]), x1=integer(argv[9]), y1=integer(argv[10]);
    const int global=integer(argv[11]);
    if (level>12 || depth>28 || rate>32 || *std::min_element(shape.begin(),shape.end())==0)
        throw std::runtime_error("level/depth/rate/shape out of range");
    Grid mesh(level);
    if (x0>=x1 || y0>=y1 || x1>=mesh.width || y1>=mesh.height)
        throw std::runtime_error("patch region outside grid");
    Cover run(mesh,shape,depth);
    int nu=0,nv=0;
    if (rate) {
        auto steps=[&](int dx,int dy) {
            return mesh.divisions(global?0:x0,global?0:y0,global?mesh.width-1:x1,
                                  global?mesh.height-1:y1,dx,dy,rate);
        };
        nu=steps(1,0); nv=steps(0,1);
    }
    for (int pass=(rate?0:1); pass<=1; ++pass) {
        for (run.row=y0; run.row<y1; ++run.row) for (run.col=x0; run.col<x1; ++run.col) {
            if (!mesh.cell(run.col,run.row)) continue;
            const auto b=mesh.controls(run.col,run.row);
            if (pass==0) run.uniform(b,nu,nv);
            else { ++run.cells; run.walk(b,0,0,0); }
        }
    }
    if (std::string(argv[12])!="-") run.labels.dump(argv[12]);
    run.report(nu,nv);
    return 0;
} catch (const std::exception& e) {
    std::cerr<<"cover: "<<e.what()<<'\n';
    return 1;
}
