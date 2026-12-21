// CTest checks the exact FullForm expansion. The optional Wolfram kernel
// probe in compact.wls also evaluates the compact and ordinary results.
#include "amp_expression.hpp"
#include "reduce.hpp"
#include <iostream>
#include <stdexcept>

namespace {
using hepcat::amp_expression;

void check(bool ok,const char* what) {
    if (!ok) throw std::runtime_error(what);
}

amp_expression formula() {
    const std::string x = "Plus[Times[x,y],Power[z,2],u1]";
    const auto y = "LoopPairB[0,0," + x + "," + x + ",4]";
    const auto z = "Plus[Times[x," + y + "],Times[y," + y + "],Power[" + y + ",2]]";
    const std::string collision = "HEPCATNative`Local`v[1]";
    // A local variable bound by With must not be lifted out of its scope.
    const auto held = "System`HoldComplete[" + x + "," + x + "]";
    const auto scope = "System`With[List[System`Set[x,3]]," + x + "]";
    return amp_expression("List[" + z + "," + z + "," + held + "," + scope + "," + collision +
                          ",\"u2\",1.25e-7]", {"x","0","m","0"}, {{{1,2},"m"}});
}

// Expand the small example without relying on a kernel. Each assignment
// may refer only to definitions that have already appeared.
std::string expand(std::string body) {
    const std::string open = "System`Module[{";
    check(body.compare(0,open.size(),open)==0,"Expected a scoped expression");
    auto start = body.find("},\n");
    const auto table = body.substr(open.size(),start-open.size());
    check(table!="HEPCATNative`Local`v","Captured existing table");
    const auto prefix = table+"[";
    std::vector<std::string> values;
    auto replace = [&](std::string text) {
        std::size_t p=0;
        while ((p=text.find(prefix,p))!=text.npos) {
            const auto end=text.find(']',p);
            const auto n=std::stoul(text.substr(p+prefix.size(),end-p-prefix.size()));
            check(n && n<=values.size(),"Forward reference");
            text.replace(p,end-p+1,values[n-1]);
            p+=values[n-1].size();
        }
        return text;
    };
    start+=3;
    while (true) {
        const auto end=body.find(";\n",start);
        if (end==body.npos) break;
        auto key=" "+prefix+std::to_string(values.size()+1)+"] = ";
        check(body.compare(start,key.size(),key)==0,"Missing local definition");
        values.push_back(replace(body.substr(start+key.size(),end-start-key.size())));
        start=end+2;
    }
    check(values.size()>=3 && body.substr(body.size()-2)=="\n]","Missing dependencies or delimiter");
    return replace(body.substr(start+1,body.size()-start-3));
}

void exercise() {
    const amp_expression small("Plus[LoopS,Power[m,2]]", {"0","m"});
    check(small.mathematica_compact()==small.mathematica() &&
          small.latex_compact()==small.latex() && small.plain_text_compact()==small.plain_text(),
          "Simple expressions acquired redundant definitions");
    const auto a=formula();
    const auto original=a.mathematica(false);
    const auto body=a.mathematica_compact(false);
    check(expand(body)==original,"Wrong FullForm after expansion");
    check(a.mathematica(false)==original && a.mathematica_compact(false)==body,
          "Rendering changed the stored expression");
    const auto paired=a.mathematica_compact();
    check(paired.find("Mass[ConstructiveDiagrams`Multiparticle[1, 2]]")!=paired.npos &&
          paired.find(body)!=paired.npos,"Missing numerator shell or compact body");
    const auto plain=a.plain_text_compact(),tex=a.latex_compact();
    check(plain.find("u1 = ")!=0 && plain.find("Result = ")!=plain.npos,"Displayed name collision");
    check(tex.find("\\mathrm{u1} &=")!=0 && tex.find("\\mathcal{M} &=")!=tex.npos,
          "Missing LaTeX alignment or captured symbol");

    // The short name M is ambiguous even though the two parameters
    // appear in separate auxiliary definitions.
    const std::string p=R"(Plus[ModelParameter["M","first","Real"],a,b])";
    const std::string q=R"(Plus[ModelParameter["M","second","Real"],c,d])";
    const amp_expression scoped("List["+p+","+p+","+q+","+q+"]",{"0"});
    for (const auto& text : {scoped.latex_compact(),scoped.plain_text_compact()})
        check(text.find("first")!=text.npos && text.find("second")!=text.npos,
              "Ambiguous model parameters");

    // More than a trillion terms if naively serialized.
    hepcat::Algebra graph;
    auto id=graph.atom("x");
    for (unsigned i=0;i<42;++i) id=graph.raw("Times",{id,id});
    const amp_expression dense(graph,id,{"0"});
    for (const auto& text : {dense.mathematica_compact(),dense.latex_compact(),dense.plain_text_compact()})
        check(text.size()<12000,"Expanded shared expression");
}
} // namespace

int main(int argc,char** argv) try {
    if (argc==2 && std::string(argv[1])=="--roundtrip") {
        const auto a=formula();
        std::cout<<"{"<<a.mathematica()<<",\n"<<a.mathematica_compact()<<",\n"
                 <<a.mathematica_compact(false)<<"}\n";
        return 0;
    }
    exercise();
    std::cout<<"Common factors expand exactly in dependency order. Scoped names, mass rules "
                "and compressed output checked.\n";
} catch (const std::exception& e) {
    std::cerr<<e.what()<<'\n';
    return 1;
}
