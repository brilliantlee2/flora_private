// All report text and plot labels are embedded for offline use.
function tr(english, chinese) {
  return document.documentElement.lang === "zh-CN" ? chinese : english;
}

Plotly.register({
  moduleType: "locale",
  name: "zh-CN",
  dictionary: {
    "Zoom": "缩放",
    "Pan": "平移",
    "Box Select": "框选",
    "Lasso Select": "套索选择",
    "Zoom in": "放大",
    "Zoom out": "缩小",
    "Autoscale": "自动缩放",
    "Reset axes": "重置坐标轴",
    "Double-click to zoom back out": "双击恢复缩放",
    "Show closest data on hover": "悬停时显示最近的数据点",
    "Compare data on hover": "悬停时比较数据",
    "Download plot as a png": "下载 PNG 图像",
    "Toggle spike lines": "切换辅助线"
  }
});

document.addEventListener("DOMContentLoaded", () => {
  const button = document.getElementById("report-language");
  document.querySelector(".library-topbar").append(button);
  const mobileMenu = document.getElementById("mobileMenuBtn");
  mobileMenu.setAttribute("aria-label", "Navigation menu");
  const englishTitle = document.title;
  const texts = [];
  // Keep the original nodes so switching does not replace controls or close definitions.
  const walker = document.createTreeWalker(document.body, NodeFilter.SHOW_TEXT);
  while (walker.nextNode()) {
    const node = walker.currentNode;
    if (node.parentElement.closest(
      "style, script, .sidebar-title, .library-topbar-title, #report-language, .js-plotly-plot, .dynamic-note[id]"
    )) continue;
    const english = node.data;
    const key = english.trim().replace(/\s+/g, " ");
    if (Object.prototype.hasOwnProperty.call(reportChinese, key)) {
      texts.push([node, english, english.replace(english.trim(), () => reportChinese[key])]);
    }
  }

  button.addEventListener("click", () => {
    document.documentElement.lang = tr("zh-CN", "en");
    document.title = tr(englishTitle, englishTitle.replace(/ Summary Report$/, " 汇总报告"));
    button.lang = tr("zh-CN", "en");
    button.querySelector("span").textContent = tr("中文", "English");
    button.title = tr("切换到中文", "Switch to English");
    button.setAttribute("aria-label", button.title);
    mobileMenu.setAttribute("aria-label", tr("Navigation menu", "导航菜单"));
    for (const [node, en, zh] of texts) node.data = tr(en, zh);
    document.querySelectorAll(".help-button").forEach(help => {
      const title = help.parentElement.querySelector("h2").textContent;
      help.setAttribute("aria-label", tr("Show definitions for " + title, "查看“" + title + "”的说明"));
    });
    renderPlots();
  });
});
