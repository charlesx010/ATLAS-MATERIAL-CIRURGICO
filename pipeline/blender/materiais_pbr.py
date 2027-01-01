"""Metais e polímeros cirúrgicos (Principled BSDF). Fatores simples viajam no GLB; o microdetalhe
procedural (escovado, jateado) é reaplicado no Blender por `aplicar_microdetalhe`."""
import bpy

# nome: (cor sRGB, metálico, rugosidade, tipo de acabamento)
MATERIAIS = {
    "aco":            ("#C9CCCF", 1.0, 0.17, "polido"),
    "aco_escovado":   ("#BFC2C4", 1.0, 0.30, "escovado"),
    "titanio":        ("#8F8C88", 1.0, 0.33, "jateado"),
    "titanio_ouro":   ("#C9A24A", 1.0, 0.28, "jateado"),
    "titanio_verde":  ("#6F9A7C", 1.0, 0.28, "jateado"),
    "titanio_azul":   ("#4D78A8", 1.0, 0.28, "jateado"),
    "titanio_magenta":("#9A5A86", 1.0, 0.28, "jateado"),
    "cromo_cobalto":  ("#D9DCDE", 1.0, 0.06, "polido"),
    "titanio_poroso": ("#76736F", 1.0, 0.62, "jateado"),
    "nitinol":        ("#A9A7A6", 1.0, 0.22, "polido"),
    "sutura":         ("#3E6FB0", 0.0, 0.62, "liso"),
    "polietileno":    ("#F0EFE8", 0.0, 0.38, "liso"),
    "ceramica":       ("#E9B7B0", 0.0, 0.08, "liso"),
    "peek":           ("#CDB892", 0.0, 0.42, "liso"),
    "cimento_pmma":   ("#DDE3D2", 0.0, 0.55, "liso"),
    "silicone_preto": ("#17181A", 0.0, 0.50, "liso"),
}


def _lin(h):
    h = h.lstrip("#")
    c = [int(h[i:i + 2], 16) / 255 for i in (0, 2, 4)]
    return tuple(x / 12.92 if x <= .04045 else ((x + .055) / 1.055) ** 2.4 for x in c) + (1.0,)


def material(nome):
    m = bpy.data.materials.get("Cirurgico_" + nome)
    if m:
        return m
    cor, met, rug, acab = MATERIAIS[nome]
    m = bpy.data.materials.new("Cirurgico_" + nome)
    m.use_nodes = True
    b = m.node_tree.nodes["Principled BSDF"]
    b.inputs["Base Color"].default_value = _lin(cor)
    b.inputs["Metallic"].default_value = met
    b.inputs["Roughness"].default_value = rug
    m["acabamento"] = acab
    return m


def aplicar_microdetalhe(m, escala=1.0):
    """Ruído fino de relevo e rugosidade em coordenadas de objeto (metros)."""
    acab = m.get("acabamento")
    if m.get("micro") or acab in (None, "liso"):
        return
    nt, n = m.node_tree, m.node_tree.nodes
    b = n["Principled BSDF"]
    tc, mp, ns, rp, bp = (n.new(t) for t in ("ShaderNodeTexCoord", "ShaderNodeMapping", "ShaderNodeTexNoise", "ShaderNodeMapRange", "ShaderNodeBump"))
    mp.inputs["Scale"].default_value = (1, 14, 14) if acab == "escovado" else (1, 1, 1)
    ns.inputs["Scale"].default_value = {"escovado": 500, "jateado": 9000, "polido": 260}[acab] * escala
    ns.inputs["Detail"].default_value = 3
    r = b.inputs["Roughness"].default_value
    d = {"escovado": .09, "jateado": .05, "polido": .035}[acab]
    rp.inputs["To Min"].default_value, rp.inputs["To Max"].default_value = r - d, r + d
    bp.inputs["Strength"].default_value = {"escovado": .05, "jateado": .10, "polido": .0}[acab]
    bp.inputs["Distance"].default_value = 0.00002
    nt.links.new(tc.outputs["Object"], mp.inputs["Vector"])
    nt.links.new(mp.outputs["Vector"], ns.inputs["Vector"])
    nt.links.new(ns.outputs["Fac"], rp.inputs["Value"])
    nt.links.new(rp.outputs["Result"], b.inputs["Roughness"])
    nt.links.new(ns.outputs["Fac"], bp.inputs["Height"])
    nt.links.new(bp.outputs["Normal"], b.inputs["Normal"])
    m["micro"] = True
