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
    "cromo_cobalto_jateado": ("#8E9092", 1.0, 0.58, "jateado"),
    "titanio_poroso": ("#76736F", 1.0, 0.62, "jateado"),
    "nitinol":        ("#A9A7A6", 1.0, 0.22, "polido"),
    "sutura":         ("#3E6FB0", 0.0, 0.62, "liso"),
    "polietileno":    ("#F0EFE8", 0.0, 0.38, "liso"),
    "ceramica":       ("#E9B7B0", 0.0, 0.08, "liso"),
    "peek":           ("#CDB892", 0.0, 0.42, "liso"),
    "cimento_pmma":   ("#DDE3D2", 0.0, 0.55, "liso"),
    "osso_cortical":  ("#D8C7A3", 0.0, 0.50, "osso"),
    "osso_esponjoso": ("#C79A72", 0.0, 0.75, "esponja"),
    "aluminio":       ("#B4B8BB", 1.0, 0.36, "jateado"),
    "aluminio_escuro":("#3A3F46", 1.0, 0.40, "jateado"),
    "fibra_carbono":  ("#1E2125", 0.0, 0.30, "carbono"),
    "composito_preto": ("#25282C", 0.0, 0.46, "liso"),
    "fenolite_marrom": ("#5B3524", 0.0, 0.34, "liso"),
    "silicone_preto": ("#17181A", 0.0, 0.50, "liso"),
    "revestimento_poroso": ("#9A958E", 1.0, 0.60, "graos"),
    "hidroxiapatita": ("#DCDAD3", 0.0, 0.85, "graos"),
    "polimero_verde": ("#3E8F5A", 0.0, 0.40, "liso"),
    "polimero_azul":  ("#2F6DB3", 0.0, 0.40, "liso"),
    "polimero_laranja": ("#D9772B", 0.0, 0.40, "liso"),
    "polimero_translucido": ("#DCE6EA", 0.0, 0.18, "liso"),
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
    if nome == "polimero_translucido": b.inputs["Transmission Weight"].default_value = .75; b.inputs["IOR"].default_value = 1.2
    return m


def aplicar_microdetalhe(m, escala=1.0):
    """Ruído fino de relevo e rugosidade em coordenadas de objeto (metros)."""
    acab = m.get("acabamento")
    if m.get("micro") or acab in (None, "liso"):
        return
    nt, n = m.node_tree, m.node_tree.nodes
    b = n["Principled BSDF"]
    if acab == "carbono":                                                # trama do tecido de carbono sob verniz
        tc, w1, w2, mm, rp = (n.new(t) for t in ("ShaderNodeTexCoord", "ShaderNodeTexWave", "ShaderNodeTexWave", "ShaderNodeMath", "ShaderNodeValToRGB")); mm.operation = "MULTIPLY"
        for w, e in ((w1, (1, 1, 1)), (w2, (1, 1, -1))): mp = n.new("ShaderNodeMapping"); mp.inputs["Scale"].default_value = e; w.bands_direction = "DIAGONAL"; w.inputs["Scale"].default_value = 75; nt.links.new(tc.outputs["Object"], mp.inputs[0]); nt.links.new(mp.outputs[0], w.inputs["Vector"])
        nt.links.new(w1.outputs["Fac"], mm.inputs[0]); nt.links.new(w2.outputs["Fac"], mm.inputs[1]); nt.links.new(mm.outputs[0], rp.inputs[0]); rp.color_ramp.elements[0].color = (.010, .011, .013, 1); rp.color_ramp.elements[1].color = (.075, .080, .088, 1)
        nt.links.new(rp.outputs[0], b.inputs["Base Color"]); b.inputs["Coat Weight"].default_value = .6; b.inputs["Coat Roughness"].default_value = .12; m["micro"] = True
        return
    if acab == "graos":                                                  # camada porosa ou de hidroxiapatita: grãos de cerca de 0,5 mm
        tc, tx, bp = (n.new(t) for t in ("ShaderNodeTexCoord", "ShaderNodeTexVoronoi", "ShaderNodeBump")); fina = b.inputs["Metallic"].default_value < .5; tx.inputs["Scale"].default_value = 4200 if fina else 1500
        bp.inputs["Strength"].default_value = .35 if fina else .9; bp.inputs["Distance"].default_value = .0001 if fina else .0004; bp.invert = True; nt.links.new(tc.outputs["Object"], tx.inputs["Vector"]); nt.links.new(tx.outputs["Distance"], bp.inputs["Height"]); nt.links.new(bp.outputs[0], b.inputs["Normal"]); m["micro"] = True
        return
    if acab in ("osso", "esponja"):                                      # cor e relevo próprios do osso; no esponjoso, poros de trabécula
        tc, tx, rp, bp = (n.new(t) for t in ("ShaderNodeTexCoord", "ShaderNodeTexNoise" if acab == "osso" else "ShaderNodeTexVoronoi", "ShaderNodeValToRGB", "ShaderNodeBump")); tx.inputs["Scale"].default_value = 240 if acab == "osso" else 720; sai = tx.outputs["Fac" if acab == "osso" else "Distance"]
        if acab == "osso": tx.inputs["Detail"].default_value = 8
        for e, p, c in zip(rp.color_ramp.elements, (.30, .62) if acab == "osso" else (.12, .55), ((.50, .36, .21, 1), (.80, .71, .54, 1)) if acab == "osso" else ((.20, .045, .025, 1), (.74, .47, .28, 1))): e.position = p; e.color = c
        bp.inputs["Strength"].default_value = .25 if acab == "osso" else .9; bp.inputs["Distance"].default_value = .0006 if acab == "osso" else .0008
        nt.links.new(tc.outputs["Object"], tx.inputs["Vector"]); nt.links.new(sai, rp.inputs[0]); nt.links.new(rp.outputs[0], b.inputs["Base Color"]); nt.links.new(sai, bp.inputs["Height"]); nt.links.new(bp.outputs[0], b.inputs["Normal"]); m["micro"] = True
        return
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
